#!/usr/bin/env bash
# The only entry point. Nothing in src/ is run any other way.
#
#   bash src/run.sh test                      the test suites, each check shown going to FAIL
#   bash src/run.sh checks [--fail]           every registered check against the input it fires on
#   bash src/run.sh pipeline                  live fetch (LPSN + NCBI), then the whole database build
#   bash src/run.sh pipeline frozen [DATE]    the whole build from a frozen snapshot
#   bash src/run.sh acquire SOURCE            network + credentials; writes frozen snapshots, nothing else
#   bash src/run.sh build                     no network, no credentials; the five name and assembly tables
#   bash src/run.sh STEP                      one later step of the build, where STEP is stage, operons,
#                                             emit, fallback, ani, genomes, workbook or finalize, run
#                                             in that order
set -euo pipefail

# Set iteration and byte collation must not reach a deposited artefact (reproducibility).
export PYTHONHASHSEED=0
export LC_ALL=C
export LANG=C

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"

CMD="${1:-}"; shift || true

# check_cred NAME stops where the credential is unset or still holds a placeholder. LPSN answers a bad
# client id or a bad password with the same 401, so an unusable value stops here, before a request.
check_cred() {
  local name="$1" val="${!1:-}"
  [[ -n "$val" ]] || { echo "FATAL: $name is not set (needed for the live fetch). See .env.example." >&2; exit 1; }
  case "$val" in
    ...|REPLACE*|'<'*|changeme|CHANGEME|your_*)
      echo "FATAL: $name still holds a placeholder. Put the real value in ~/.lactotypedb.env." >&2
      exit 1 ;;
  esac
}

case "$CMD" in
  test)
    # Every suite the build owns. Each return code is checked.
    python3 src/test_lib.py "$@" || exit 1
    python3 src/test_fallback.py || exit 1
    python3 workflow/pipeline/test_chimera_screen.py || exit 1
    bash workflow/test_classify_stops.sh || exit 1
    bash src/test_credentials.sh || exit 1
    python3 -m pytest -q workflow/test_references.py workflow/test_read_input.py workflow/test_rank_calls.py workflow/test_step3.py || exit 1
    exec python3 -m pytest -q src/test_sources.py src/test_stage.py src/test_acquire.py src/test_genomes.py src/test_species_changes.py
    ;;
  checks)  exec python3 src/checks.py "$@" ;;
  build)   exec python3 src/build.py "$@" ;;
  stage)   exec python3 src/stage.py "$@" ;;
  operons) exec python3 src/operons.py "$@" ;;
  emit)    exec python3 src/emit.py "$@" ;;
  fallback) exec python3 src/fallback.py "$@" ;;
  ani)     exec python3 src/ani.py "$@" ;;
  genomes) exec python3 src/genomes.py "$@" ;;
  workbook) exec python3 src/workbook.py "$@" ;;
  finalize) exec python3 src/finalize.py "$@" ;;
  pipeline)
    # End-to-end: the single "run the database" command.
    #   run.sh pipeline               live fetch (LPSN + NCBI), then build the database
    #   run.sh pipeline frozen        build from the snapshot already named in CURRENT.json
    #   run.sh pipeline frozen DATE   reproduce a specific locked snapshot
    #   The frozen forms use the network only to download a staged genome absent from data/genomes/.
    MODE="${1:-live}"
    case "$MODE" in live|frozen) ;; *)
      echo "FATAL: pipeline takes 'frozen [DATE]' or nothing for a live build, not '$MODE'" >&2; exit 2 ;; esac
    if [[ "$MODE" == "live" ]]; then
      if [[ -f "$HOME/.lactotypedb.env" ]]; then
        set -a; # shellcheck disable=SC1091
        source "$HOME/.lactotypedb.env"; set +a
      fi
      for v in NCBI_API_KEY LPSN_USER LPSN_PASS; do check_cred "$v"; done
      python3 src/acquire.py all || exit 1
    else
      python3 src/snapshot.py checkout "${2:-}" || exit 1
    fi
    python3 src/build.py   || exit 1
    python3 src/stage.py   || exit 1
    python3 src/operons.py || exit 1
    python3 src/emit.py    || exit 1
    python3 src/fallback.py || exit 1
    python3 src/ani.py     || exit 1
    python3 src/genomes.py || exit 1
    python3 src/workbook.py || exit 1
    exec python3 src/finalize.py
    ;;
  acquire)
    # Credentials live outside the tree, are created by the operator, and are referenced
    # by variable name only. Never write a secret into a shell command.
    #
    #   run.sh acquire nucleotide   NCBI only. Fetches the accessions LPSN names.
    #   run.sh acquire lpsn         LPSN only. Walks family 728 by parent id.
    #   run.sh acquire assembly     NCBI only. assembly_summary, scoped by taxid subtree.
    #
    # The operator supplies credentials, either in the env file or already exported in the
    # shell. Neither is ever written into a command here. If a step's credential is absent
    # from both, that step refuses to run.
    if [[ -f "$HOME/.lactotypedb.env" ]]; then
      set -a; # shellcheck disable=SC1091
      source "$HOME/.lactotypedb.env"; set +a
    else
      echo "note: ~/.lactotypedb.env is absent; using credentials already in the environment." >&2
    fi

    STEP="${1:-}"
    case "$STEP" in
      nucleotide|assembly|refseq_nr|insdc_16s) check_cred NCBI_API_KEY ;;
      ncbi_ani)            ;;   # one public file, no credential
      lpsn)                check_cred LPSN_USER; check_cred LPSN_PASS ;;
      all)                 check_cred NCBI_API_KEY; check_cred LPSN_USER; check_cred LPSN_PASS ;;
      *) echo "usage: run.sh acquire {nucleotide|lpsn|assembly|refseq_nr|insdc_16s|ncbi_ani|all}" >&2; exit 2 ;;
    esac
    exec python3 src/acquire.py "$@"
    ;;
  *)
    awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "${BASH_SOURCE[0]}" >&2
    exit 2 ;;
esac
