#!/usr/bin/env bash
# Runs the three stages in order and reconciles the feature counts between them.
#
#   stage 1  named taxonomy + family verdict   (DADA2 + SILVA 138.2)
#   stage 2  species rule-out within the family (unassigner, hard 0.975, constant rate)
#   stage 3  novelty cascade + de novo clustering (vsearch)
#
# Stage 1 dominates the runtime and is chunked across processes. Features are classified
# independently, but dada2's bootstrap draws depend on which features share a chunk, so the chunking
# changes bootstrap values and, at the minBoot thresholds, some family verdicts and genus calls.
# article_v1.1.0/workflow/case_food/README.md gives the measured effect on the worked example, and the chunking is
# part of a run's configuration. A fixed thread count per process is used because it runs faster
# than handing every core to one process. Repeat runs, at the same or a different thread count,
# differ in the bootstrap values of a few features by one point and changed no verdict, so the
# stage 1 table is not byte-identical between runs, and across machines it cannot be.
#
# Usage:
#   run_pipeline.sh --input <features.fasta> --outdir <dir>
#                   [--chunks N] [--threads-per-chunk 8] [--stage2-jobs 8]
#                   [--multicopy <fa>] [--conspecific <fa>] [--abundance <tsv>]
#                   [--chimera-calls <tsv>] [--abstaining <csv>]
#                   [--silva-trainset <silva_nr99_v138.2_toGenus_trainset.fa.gz>]
#   run_pipeline.sh --check [options]    look for the environments and the SILVA file, and end
set -euo pipefail

BIN="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$BIN/repo_root.sh"
REPO="$(ltdb_repo_root "$BIN")" || exit 1
INPUT=""; OUTDIR=""; CHUNKS=1; TPC=8; S2JOBS=8
# Concurrency cap, separate from the chunk count. The chunk count sets how much work a stopped run loses, at
# most one chunk. Concurrency sets the memory, because each stage-1 process loads its own copy of SILVA
# (measured at ~4.4 GB).
MAXCONC=0
# Admission control on free memory as well as on the process count. The memory of a process grows with the
# chunk size (measured: 4.4 GB at 6,250 features per chunk, 14 GB at 84,973), so a concurrency limit derived
# from one chunk size can exceed the memory at another. A chunk waits until the computer can hold it.
MIN_FREE_GB=40
# Seconds to wait after launching a chunk before considering the next. A stage-1 process does not reach
# its working-set size until it has loaded the reference and begun classifying, so a free-memory check at
# admission time is blind to everything already admitted and still growing. Without a stagger the whole
# concurrency budget is admitted in the first seconds, while memory still looks free.
LAUNCH_STAGGER=45
MULTICOPY=""; CONSPECIFIC=""; ABUNDANCE=""
# The fallback inserts and the region map for stage 3's filter g, the described-but-unrepresented screen.
# Both are passed through unchanged. Stage 3 refuses filter g without --featregion.
FALLBACK=""; FEATREGION=""
# Stage 3's filter a reads the per-variant calls of pipeline/chimera_screen.py, and its per-candidate
# fallback record reads the release ledger's abstained names. Both pass through unchanged.
CHIMERA_CALLS=""; ABSTAINING=""
CHECK=0; SILVA_TRAINSET="${HOME:-}/databases/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz"
# Stage 3 flags novel candidates that sit far from every type strain, i.e. features stage 1 may have
# admitted to the family in error. It is the reference stage 2 rules out against.
# Resolved from this repository rather than from a literal home directory. The reference ships here, so a
# clone anywhere must find it (see repo_root.sh).
TYPESTRAINS="$REPO/outputs/classifier/db/unassigner_species.fasta"
# The environment is looked for by name in each conda installation, and its versions are checked below.
RSCRIPT=""
ENVNAME=""
mapfile -t CONDA_ROOTS < <(ltdb_conda_roots)
for e in ${LTDB_DADA2_ENVS:-dada2}; do
  for root in "${CONDA_ROOTS[@]}"; do
    [ -z "$RSCRIPT" ] && [ -x "$root/envs/$e/bin/Rscript" ] && RSCRIPT="$root/envs/$e/bin/Rscript"
  done
done
for e in ${LTDB_CLASSIFIER_ENVS:-ltdb_classifier}; do
  for root in "${CONDA_ROOTS[@]}"; do
    [ -z "$ENVNAME" ] && [ -x "$root/envs/$e/bin/python" ] && ENVNAME="$e"
  done
done

while [ $# -gt 0 ]; do
  case "$1" in
    --input)             INPUT=$2; shift 2 ;;
    --outdir)            OUTDIR=$2; shift 2 ;;
    --chunks)            CHUNKS=$2; shift 2 ;;
    --max-concurrent)    MAXCONC=$2; shift 2 ;;
    --min-free-gb)       MIN_FREE_GB=$2; shift 2 ;;
    --launch-stagger)    LAUNCH_STAGGER=$2; shift 2 ;;
    --threads-per-chunk) TPC=$2; shift 2 ;;
    --stage2-jobs)       S2JOBS=$2; shift 2 ;;
    --multicopy)         MULTICOPY=$2; shift 2 ;;
    --conspecific)       CONSPECIFIC=$2; shift 2 ;;
    --abundance)         ABUNDANCE=$2; shift 2 ;;
    --fallback)          FALLBACK=$2; shift 2 ;;
    --featregion)        FEATREGION=$2; shift 2 ;;
    --chimera-calls)     CHIMERA_CALLS=$2; shift 2 ;;
    --abstaining)        ABSTAINING=$2; shift 2 ;;
    --typestrains)       TYPESTRAINS=$2; shift 2 ;;
    --rscript)           RSCRIPT=$2; shift 2 ;;
    --env)               ENVNAME=$2; shift 2 ;;
    --check)             CHECK=1; shift ;;
    --silva-trainset)    SILVA_TRAINSET=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -x "$RSCRIPT" ] || {
  echo "FATAL: no Rscript in a conda environment named ${LTDB_DADA2_ENVS:-dada2} under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       Name the environment with LTDB_DADA2_ENVS, or pass --rscript <path>." >&2; exit 1; }
[ -n "$ENVNAME" ] || {
  echo "FATAL: no conda environment named ${LTDB_CLASSIFIER_ENVS:-ltdb_classifier} under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       workflow/README.md, 'Set up once', has the command. LTDB_CLASSIFIER_ENVS or --env gives another name." >&2; exit 1; }

# Assert the tool versions from the line the interpreter prints, not from its exit status. The whole
# validation record is tied to these versions. An interpreter that runs nothing and exits 0, such as
# /bin/true, prints no line and stops here, as a wrong version does.
DADA2_PIN="1.38.0"; R_PIN="4.5.3"   # the validated build
RVER=$("$RSCRIPT" -e 'cat(sprintf("dada2 %s R %s.%s\n", as.character(packageVersion("dada2")), R.version$major, R.version$minor))' 2>/dev/null || true)
[ "$RVER" = "dada2 $DADA2_PIN R $R_PIN" ] || {
  echo "FATAL: $RSCRIPT reports '${RVER:-no version line}'; the validated build is dada2 $DADA2_PIN with R $R_PIN." >&2
  echo "       Check with: $RSCRIPT -e 'packageVersion(\"dada2\")'" >&2; exit 1; }
[ -s "$SILVA_TRAINSET" ] || {
  echo "FATAL: the SILVA training set is not at $SILVA_TRAINSET." >&2
  echo "       workflow/README.md, 'Set up once', has the command that fetches it. --silva-trainset names another place." >&2; exit 1; }
echo "  guard: dada2 $DADA2_PIN / R $R_PIN"
[ "$CHECK" -eq 0 ] || exit 0
[ -n "$INPUT" ] && [ -n "$OUTDIR" ] || { echo "--input and --outdir are required" >&2; exit 2; }
[ -s "$INPUT" ] || { echo "FATAL: input missing or empty: $INPUT" >&2; exit 1; }
mkdir -p "$OUTDIR"

count_fasta () {
  local n
  [ -s "$1" ] || { echo 0; return; }
  n=$(grep -c '^>' "$1" 2>/dev/null || true)
  echo "${n:-0}"
}

N_INPUT=$(count_fasta "$INPUT")
echo "pipeline: $N_INPUT input features -> $OUTDIR"
START=$(date +%s)

## ------------------------------------------------------------------ stage 1 (chunked)
mkdir -p "$OUTDIR/stage1"
[ "$CHUNKS" -le "$N_INPUT" ] || CHUNKS=$N_INPUT
if [ "$CHUNKS" -le 1 ]; then
  "$RSCRIPT" "$BIN/stage1_classify.R" --input "$INPUT" --outdir "$OUTDIR/stage1" \
      --threads "$TPC" --reference "$SILVA_TRAINSET"
  cp "$OUTDIR/stage1/stage1.tsv" "$OUTDIR/stage1_all.tsv"
  s1prov=("$OUTDIR/stage1/stage1.provenance.tsv")
else
  mkdir -p "$OUTDIR/stage1/chunks"
  rm -f "${OUTDIR:?}"/stage1/chunks/c*.fasta      # an earlier run can have had more chunks
  # Round-robin so every chunk carries a comparable mix; a contiguous split would put all of one study
  # in one chunk and make per-chunk counts uninterpretable.
  awk -v N="$CHUNKS" -v D="$OUTDIR/stage1/chunks" \
      '/^>/{c=(++i-1)%N} {print > (D "/c" c ".fasta")}' "$INPUT"
  n_written=$(ls "$OUTDIR/stage1/chunks"/c*.fasta 2>/dev/null | wc -l)
  [ "$n_written" -eq "$CHUNKS" ] || { echo "FATAL: expected $CHUNKS chunks, wrote $n_written" >&2; exit 1; }

  # A chunk is skipped only if its output verifies against its input. A truncated table from a killed process
  # would otherwise give a partial run that still reconciles downstream, because every later count derives
  # from the merged table.
  [ "$MAXCONC" -gt 0 ] || MAXCONC=$CHUNKS
  echo "  stage 1: $CHUNKS chunk(s), at most $MAXCONC running concurrently"
  pids=(); n_skip=0; n_run=0
  for f in "$OUTDIR/stage1/chunks"/c*.fasta; do
    id=$(basename "$f" .fasta)
    out="$OUTDIR/stage1/stage1_chunk$id.tsv"; prov="$OUTDIR/stage1/stage1_chunk$id.provenance.tsv"
    made="$OUTDIR/stage1/stage1_chunk$id.input.sha256"
    now="$(sha256sum < "$f" | cut -d' ' -f1)"
    if [ -s "$out" ] && [ -s "$prov" ]; then
      want=$(count_fasta "$f")
      have=$(( $(wc -l < "$out") - 1 ))
      if [ "$have" -eq "$want" ] && [ "$(cat "$made" 2>/dev/null)" = "$now" ]; then
        echo "  resume: chunk $id already complete and verified ($have rows) -- skipping"
        n_skip=$((n_skip+1)); continue
      fi
      echo "  resume: chunk $id is incomplete or was made from other sequences ($have rows for $want features) -- re-running"
      rm -f "$out" "$prov"
    fi
    echo "$now" > "$made"
    # Block until a slot frees. `wait -n` returns when any one child exits, so memory stays bounded by
    # MAXCONC regardless of how many chunks the run is split into.
    while [ "$(jobs -rp | wc -l)" -ge "$MAXCONC" ]; do wait -n 2>/dev/null || break; done
    # Then wait for headroom. Without this, a run that fits at one chunk size drives the computer into swap at
    # another.
    waited=0
    while :; do
      free_gb=$(free -g | awk '/Mem:/{print $7}')
      [ "${free_gb:-0}" -ge "$MIN_FREE_GB" ] && break
      if [ "$(jobs -rp | wc -l)" -eq 0 ]; then
        echo "  WARNING: only ${free_gb}GB free with no chunk running; proceeding (raise --min-free-gb or shrink chunks)" >&2
        break
      fi
      [ $((waited % 60)) -eq 0 ] && echo "  waiting for memory: ${free_gb}GB free, need ${MIN_FREE_GB}GB"
      sleep 10; waited=$((waited+10))
    done
    n_run=$((n_run+1))
    "$RSCRIPT" "$BIN/stage1_classify.R" --input "$f" --outdir "$OUTDIR/stage1" \
        --chunk "$id" --threads "$TPC" --reference "$SILVA_TRAINSET" \
        > "$OUTDIR/stage1/$id.log" 2>&1 &
    pids+=($!)
    # Let this process reach its working set before admitting the next, so the memory check above sees
    # the true cost of what is already running rather than a stale free-memory reading.
    [ "$LAUNCH_STAGGER" -gt 0 ] && [ "$n_run" -lt "$MAXCONC" ] && sleep "$LAUNCH_STAGGER"
  done
  echo "  stage 1: $n_run chunk(s) to run, $n_skip reused from a previous run"
  fail=0
  for p in ${pids[@]+"${pids[@]}"}; do wait "$p" || fail=1; done
  [ "$fail" -eq 0 ] || { echo "FATAL: at least one stage 1 chunk failed; see $OUTDIR/stage1/*.log" >&2; exit 1; }

  # Merge the tables of this run's chunks, keeping exactly one header.
  first=1; s1prov=()
  : > "$OUTDIR/stage1_all.tsv"
  for f in "$OUTDIR/stage1/chunks"/c*.fasta; do
    t="$OUTDIR/stage1/stage1_chunk$(basename "$f" .fasta).tsv"; s1prov+=("${t%.tsv}.provenance.tsv")
    if [ "$first" -eq 1 ]; then cat "$t" >> "$OUTDIR/stage1_all.tsv"; first=0
    else tail -n +2 "$t" >> "$OUTDIR/stage1_all.tsv"; fi
  done
fi

N_S1=$(( $(wc -l < "$OUTDIR/stage1_all.tsv") - 1 ))
# A feature lost between input and stage 1 would silently shrink every downstream denominator.
[ "$N_S1" -eq "$N_INPUT" ] || { echo "FATAL: stage 1 returned $N_S1 rows for $N_INPUT input features" >&2; exit 1; }
echo "pipeline: stage 1 reconciled $N_S1 / $N_INPUT"

## ------------------------------------------------------------------ stage 2
"$BIN/stage2_ruleout.sh" --stage1 "$OUTDIR/stage1_all.tsv" --fasta "$INPUT" \
    --outdir "$OUTDIR/stage2" --jobs "$S2JOBS" --env "$ENVNAME"

## ------------------------------------------------------------------ stage 3
# Stage 3 takes its sequences from the oriented stage-2 file. Its candidate set is the stage-2 not_assigned
# subset, which is a subset of in_family, so that file covers every sequence it needs. The searches of stage 3
# read the plus strand only, so a sequence taken from the raw input could miss its match.
"$BIN/stage3_novelty.sh" --stage2 "$OUTDIR/stage2/stage2_summary.tsv" \
    --fasta "$OUTDIR/stage2/in_family.oriented.fasta" \
    --outdir "$OUTDIR/stage3" --threads "$TPC" --env "$ENVNAME" \
    ${MULTICOPY:+--multicopy "$MULTICOPY"} \
    ${CONSPECIFIC:+--conspecific "$CONSPECIFIC"} \
    ${ABUNDANCE:+--abundance "$ABUNDANCE"} \
    ${FALLBACK:+--fallback "$FALLBACK"} \
    ${FEATREGION:+--featregion "$FEATREGION"} \
    ${CHIMERA_CALLS:+--chimera-calls "$CHIMERA_CALLS"} \
    ${ABSTAINING:+--abstaining "$ABSTAINING"} \
    ${TYPESTRAINS:+--typestrains "$TYPESTRAINS"}

## ------------------------------------------------------------------ combined report
# The report runs under the python of the classifier environment resolved above, chosen before the
# here-document and run as exactly one command. A fallback written as `a - <<'PY' || b - <<'PY'`
# binds the here-document to the second command alone, so the first would read its program from
# the script's own stdin.
PYBIN="$(ltdb_env_bin "$ENVNAME")/python"
[ -x "$PYBIN" ] || { echo "FATAL: no python in the $ENVNAME environment for the cross-stage reconciliation report" >&2; exit 1; }
"$PYBIN" - "$OUTDIR" <<'PY'
import csv, os, sys
d = sys.argv[1]
s1 = list(csv.DictReader(open(os.path.join(d, "stage1_all.tsv")), delimiter="\t"))
verd = {}
for r in s1:
    verd[r["verdict"]] = verd.get(r["verdict"], 0) + 1
s2p = os.path.join(d, "stage2", "stage2_summary.tsv")
s2 = list(csv.DictReader(open(s2p), delimiter="\t")) if os.path.exists(s2p) else []
calls = {}
for r in s2:
    calls[r["call"]] = calls.get(r["call"], 0) + 1
s3p = os.path.join(d, "stage3", "stage3_fate.tsv")
s3 = list(csv.DictReader(open(s3p), delimiter="\t")) if os.path.exists(s3p) else []
fates = {}
for r in s3:
    fates[r["fate"]] = fates.get(r["fate"], 0) + 1
lines = ["stage\toutcome\tcount"]
for k in ("in_family", "out_of_family", "ambiguous_higher_rank", "unplaced"):
    lines.append(f"stage1\t{k}\t{verd.get(k,0)}")
for k in ("assigned", "ambiguous", "not_assigned"):
    lines.append(f"stage2\t{k}\t{calls.get(k,0)}")
for k in sorted(fates):
    lines.append(f"stage3\t{k}\t{fates[k]}")
open(os.path.join(d, "pipeline_summary.tsv"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
# Every in_family feature must appear in stage 2, and every not_assigned feature in stage 3.
if s2 and len(s2) != verd.get("in_family", 0):
    sys.exit(f"FATAL: stage2 has {len(s2)} rows for {verd.get('in_family',0)} in_family features")
if s3 and len(s3) != calls.get("not_assigned", 0):
    sys.exit(f"FATAL: stage3 has {len(s3)} rows for {calls.get('not_assigned',0)} not_assigned features")
PY

## ------------------------------------------------------------------ provenance roll-up
{
  printf 'pipeline\tlactotypedb_workflow\n'
  printf 'input\t%s\n' "$(readlink -f "$INPUT")"
  printf 'input_features\t%s\n' "$N_INPUT"
  printf 'chunks\t%s\n' "$CHUNKS"
  printf 'threads_per_chunk\t%s\n' "$TPC"
  printf 'host\t%s\n' "$(hostname)"
  printf 'rscript_resolved\t%s\n' "$RSCRIPT"
  printf 'unassigner_env\t%s\n' "$ENVNAME"
  printf 'elapsed_seconds\t%s\n' "$(( $(date +%s) - START ))"
} > "$OUTDIR/pipeline.provenance.tsv"
for p in "${s1prov[@]}" "$OUTDIR"/stage2/stage2.provenance.tsv "$OUTDIR"/stage3/stage3.provenance.tsv; do
  [ -s "$p" ] && { printf '\n# %s\n' "$(basename "$p")" >> "$OUTDIR/pipeline.provenance.tsv"; cat "$p" >> "$OUTDIR/pipeline.provenance.tsv"; }
done

echo "pipeline: complete in $(( $(date +%s) - START ))s -> $OUTDIR/pipeline_summary.tsv"
