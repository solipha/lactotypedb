#!/usr/bin/env bash
# The only entry point. Nothing in src/ is run any other way.
#
#   bash src/run.sh test      primitives, each shown going to FAIL   (no network, no creds)
#   bash src/run.sh acquire   network + credentials; writes frozen snapshots, nothing else
#   bash src/run.sh build     no network, no credentials; regenerates every table and the FASTA
#   bash src/run.sh checks    every registered check against the input it fires on
set -euo pipefail

# Set iteration and byte collation must not reach a deposited artefact (reproducibility).
export PYTHONHASHSEED=0
export LC_ALL=C
export LANG=C

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"

CMD="${1:-}"; shift || true

case "$CMD" in
  test)
    # Every suite the build owns, each return code checked: a test the build never invokes is
    # documentation, and a suite whose exit code is discarded is worse.
    python3 src/test_lib.py "$@" || exit 1
    python3 src/test_fallback.py || exit 1
    exec python3 -m pytest -q src/test_quarantine.py
    ;;
  checks)  exec python3 src/checks.py "$@" ;;
  build)   exec python3 src/build.py "$@" ;;
  stage)   exec python3 src/stage.py "$@" ;;
  operons) exec python3 src/operons.py "$@" ;;
  emit)    exec python3 src/emit.py "$@" ;;
  fallback) exec python3 src/fallback.py "$@" ;;
  ani_coherence) exec python3 src/ani_coherence.py "$@" ;;
  accounting) exec python3 src/accounting.py "$@" ;;
  summary) exec python3 src/summary.py "$@" ;;
  supplement) exec python3 src/supplement.py "$@" ;;
  finalize) exec python3 src/finalize.py "$@" ;;
  pipeline)
    # End-to-end: the single "run the database" command.
    #   run.sh pipeline               live fetch (LPSN + NCBI), then build the database
    #   run.sh pipeline frozen        build from the snapshot already named in CURRENT.json (no network)
    #   run.sh pipeline frozen DATE   reproduce a specific locked snapshot (no network)
    MODE="${1:-live}"
    if [[ "$MODE" == "live" ]]; then
      if [[ -f "$HOME/.lactotypedb.env" ]]; then
        set -a; # shellcheck disable=SC1091
        source "$HOME/.lactotypedb.env"; set +a
      fi
      for v in NCBI_API_KEY LPSN_USER LPSN_PASS; do
        [[ -n "${!v:-}" ]] || { echo "FATAL: $v not set (needed for the live fetch)" >&2; exit 1; }
      done
      python3 src/acquire.py all || exit 1
    elif [[ "$MODE" == "frozen" && -n "${2:-}" ]]; then
      python3 src/snapshot.py checkout "$2" || exit 1
    fi
    python3 src/build.py   || exit 1
    python3 src/stage.py   || exit 1
    python3 src/operons.py || exit 1
    python3 src/emit.py    || exit 1
    python3 src/fallback.py || exit 1
    python3 src/ani_coherence.py || exit 1
    python3 src/accounting.py || exit 1
    python3 src/summary.py || exit 1
    python3 src/supplement.py || exit 1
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

    # A placeholder is not a credential. LPSN answers a bad client id or a bad password
    # with the same 401, so an unusable value must fail here, not three layers down.
    check_cred() {
      local name="$1" val="${!1:-}"
      [[ -n "$val" ]] || { echo "FATAL: $name is not set in ~/.lactotypedb.env" >&2; exit 1; }
      case "$val" in
        ...|REPLACE*|'<'*|changeme|CHANGEME)
          echo "FATAL: $name still holds a placeholder. Put the real value in ~/.lactotypedb.env." >&2
          exit 1 ;;
      esac
    }

    STEP="${1:-}"
    case "$STEP" in
      nucleotide|assembly|refseq_nr|insdc_16s) check_cred NCBI_API_KEY ;;
      lpsn)                check_cred LPSN_USER; check_cred LPSN_PASS ;;
      all)                 check_cred NCBI_API_KEY; check_cred LPSN_USER; check_cred LPSN_PASS ;;
      *) echo "usage: run.sh acquire {nucleotide|lpsn|assembly|refseq_nr|insdc_16s|all}" >&2; exit 2 ;;
    esac
    exec python3 src/acquire.py "$@"
    ;;
  *)
    sed -n '2,8p' "${BASH_SOURCE[0]}" >&2
    exit 2 ;;
esac
