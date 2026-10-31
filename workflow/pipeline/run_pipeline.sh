#!/usr/bin/env bash
# Orchestrator -- runs the three stages in order and reconciles feature counts between them.
#
#   stage 1  named taxonomy + family verdict   (DADA2 + SILVA 138.2)
#   stage 2  species rule-out within the family (unassigner, hard 0.975, constant rate)
#   stage 3  novelty cascade + de novo clustering (vsearch)
#
# Stage 1 dominates the runtime and is chunked across processes. Features are classified
# independently, but dada2's bootstrap draws depend on which features share a chunk, so the chunking
# changes bootstrap values and, at the minBoot thresholds, some family verdicts and genus calls.
# workflow/case_food/README.md gives the measured effect on the worked example, and the chunking is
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
set -euo pipefail

BIN="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$BIN/repo_root.sh"
REPO="$(ltdb_repo_root "$BIN")" || exit 1
INPUT=""; OUTDIR=""; CHUNKS=1; TPC=8; S2JOBS=8
# Concurrency cap, separate from chunk count. Chunk count sets RESUME GRANULARITY (a dead run loses at
# most one chunk of work); concurrency sets MEMORY (each stage-1 process loads its own copy of SILVA,
# measured at ~4.4 GB). Launching every chunk at once ties the two together and forces coarse chunks.
MAXCONC=0
# Admission control on FREE MEMORY, not just process count. Per-process memory scales with CHUNK SIZE
# (measured: 4.4 GB at 6,250 features/chunk, 14 GB at 84,973 -- roughly 3.6 GB base + 0.12 MB/feature),
# so a concurrency limit derived from one chunk size silently over-commits at another. This guard does
# not depend on that model being right: a chunk simply waits until the machine can hold it.
MIN_FREE_GB=40
# Seconds to wait after launching a chunk before considering the next. A stage-1 process does not reach
# its working-set size until it has loaded the reference and begun classifying, so a free-memory check at
# admission time is blind to everything already admitted and still growing. Without a stagger the whole
# concurrency budget is admitted in the first seconds while memory still looks free -- observed twice:
# 24 processes admitted instantly, each grew to 10 GB, and the guard logged zero wait events while the
# machine went to 0 GB free. The stagger is what makes the free-memory check meaningful.
LAUNCH_STAGGER=45
MULTICOPY=""; CONSPECIFIC=""; ABUNDANCE=""
# Stage 3's filter g, the described-but-unrepresented screen. These were absent here while the stage 3
# of record was run with them, so the orchestrator could not express the run it is supposed to drive and
# the record had to be produced by a hand invocation (the code that ran is not the code
# in the repository). Both are passed through unchanged; stage 3 refuses filter g without --featregion.
FALLBACK=""; FEATREGION=""
# Stage 3's filter a reads the per-variant calls of pipeline/chimera_screen.py, and its per-candidate
# fallback record reads the release ledger's abstained names. Both pass through unchanged.
CHIMERA_CALLS=""; ABSTAINING=""
# Two-machine split. Stage 1 is the only splittable part, because features are classified
# independently, and the chunking is part of the run's configuration (see the header). Stages 2 and 3 need the MERGED
# stage-1 table (stage 2 must see every in_family feature at once) and run on one host.
STAGE1_ONLY=0; FROM_STAGE1=""; SILVA_TRAINSET=""
# Stage 3 flags novel candidates that sit far from every type strain, i.e. features stage 1 may have
# admitted to the family in error. It is the same 460-sequence reference stage 2 rules out against.
# Resolved from this repository rather than from a literal home directory. The reference ships here, so a
# clone anywhere must find it (see repo_root.sh).
TYPESTRAINS="$REPO/outputs/classifier/db/unassigner_species.fasta"
# Environment names differ per host. Resolve by searching for the env that EXISTS rather than assuming a
# path: a hardcoded path that happens to exist on another machine would run an unvalidated build silently.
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
    --stage1-only)       STAGE1_ONLY=1; shift ;;
    --from-stage1)       FROM_STAGE1=$2; shift 2 ;;
    --silva-trainset)    SILVA_TRAINSET=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -n "$INPUT" ] && [ -n "$OUTDIR" ] || { echo "--input and --outdir are required" >&2; exit 2; }
[ -s "$INPUT" ] || { echo "FATAL: input missing or empty: $INPUT" >&2; exit 1; }
[ -x "$RSCRIPT" ] || {
  echo "FATAL: no Rscript in a conda environment named ${LTDB_DADA2_ENVS:-dada2} under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       Name the environment with LTDB_DADA2_ENVS, or pass --rscript <path>." >&2; exit 1; }
[ -n "$ENVNAME" ] || {
  echo "FATAL: no conda environment named ${LTDB_CLASSIFIER_ENVS:-ltdb_classifier} under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       Build it with workflow/env/build_env.sh, or name it with LTDB_CLASSIFIER_ENVS or --env." >&2; exit 1; }

# Assert the tool versions from the line the interpreter prints, not from its exit status. The whole
# validation record is tied to these versions. An interpreter that runs nothing and exits 0, such as
# /bin/true, prints no line and stops here, as a wrong version does.
DADA2_PIN="1.38.0"; R_PIN="4.5.3"   # the validated build
RVER=$("$RSCRIPT" -e 'cat(sprintf("dada2 %s R %s.%s\n", as.character(packageVersion("dada2")), R.version$major, R.version$minor))' 2>/dev/null || true)
[ "$RVER" = "dada2 $DADA2_PIN R $R_PIN" ] || {
  echo "FATAL: $RSCRIPT reports '${RVER:-no version line}'; the validated build is dada2 $DADA2_PIN with R $R_PIN." >&2
  echo "       Check with: $RSCRIPT -e 'packageVersion(\"dada2\")'" >&2; exit 1; }
echo "  guard: dada2 $DADA2_PIN / R $R_PIN"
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

if [ -n "$FROM_STAGE1" ]; then
  [ -s "$FROM_STAGE1" ] || { echo "FATAL: --from-stage1 table missing: $FROM_STAGE1" >&2; exit 1; }
  mkdir -p "$OUTDIR/stage1"
  cp "$FROM_STAGE1" "$OUTDIR/stage1_all.tsv"
  N_S1=$(( $(wc -l < "$OUTDIR/stage1_all.tsv") - 1 ))
  # The merged table must cover the whole input; a short merge would silently shrink every downstream
  # denominator, and stages 2-3 would still reconcile against the short table and look correct.
  [ "$N_S1" -eq "$N_INPUT" ] || { echo "FATAL: merged stage1 has $N_S1 rows for $N_INPUT input features" >&2; exit 1; }
  echo "pipeline: adopted merged stage 1 ($N_S1 rows) from $FROM_STAGE1"
fi

if [ -z "$FROM_STAGE1" ]; then

## ------------------------------------------------------------------ stage 1 (chunked)
mkdir -p "$OUTDIR/stage1"
if [ "$CHUNKS" -le 1 ]; then
  "$RSCRIPT" "$BIN/stage1_classify.R" --input "$INPUT" --outdir "$OUTDIR/stage1" \
      --threads "$TPC" ${SILVA_TRAINSET:+--reference "$SILVA_TRAINSET"}
  cp "$OUTDIR/stage1/stage1.tsv" "$OUTDIR/stage1_all.tsv"
else
  mkdir -p "$OUTDIR/stage1/chunks"
  # Round-robin so every chunk carries a comparable mix; a contiguous split would put all of one study
  # in one chunk and make per-chunk counts uninterpretable.
  awk -v N="$CHUNKS" -v D="$OUTDIR/stage1/chunks" \
      '/^>/{c=(++i-1)%N} {print > (D "/c" c ".fasta")}' "$INPUT"
  n_written=$(ls "$OUTDIR/stage1/chunks"/c*.fasta 2>/dev/null | wc -l)
  [ "$n_written" -eq "$CHUNKS" ] || { echo "FATAL: expected $CHUNKS chunks, wrote $n_written" >&2; exit 1; }

  # RESUME: a chunk is skipped only if its output VERIFIES against its input. A truncated table from a
  # killed process is the case that matters -- trusting mere existence would silently produce a partial
  # run that still reconciles downstream, because every later count derives from the merged table.
  [ "$MAXCONC" -gt 0 ] || MAXCONC=$CHUNKS
  echo "  stage 1: $CHUNKS chunk(s), at most $MAXCONC running concurrently"
  pids=(); n_skip=0; n_run=0
  for f in "$OUTDIR/stage1/chunks"/c*.fasta; do
    id=$(basename "$f" .fasta)
    out="$OUTDIR/stage1/stage1_chunk$id.tsv"; prov="$OUTDIR/stage1/stage1_chunk$id.provenance.tsv"
    if [ -s "$out" ] && [ -s "$prov" ]; then
      want=$(count_fasta "$f")
      have=$(( $(wc -l < "$out") - 1 ))
      if [ "$have" -eq "$want" ]; then
        echo "  resume: chunk $id already complete and verified ($have rows) -- skipping"
        n_skip=$((n_skip+1)); continue
      fi
      echo "  resume: chunk $id is INCOMPLETE ($have rows for $want features) -- re-running"
      rm -f "$out" "$prov"
    fi
    # Block until a slot frees. `wait -n` returns when any one child exits, so memory stays bounded by
    # MAXCONC regardless of how many chunks the run is split into.
    while [ "$(jobs -rp | wc -l)" -ge "$MAXCONC" ]; do wait -n 2>/dev/null || break; done
    # Then wait for headroom. Without this, a run that fits at one chunk size drives the machine into
    # swap at another. Measured on one run: 238 GB used, swap exhausted, CPU stalled at 48% on I/O.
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
        --chunk "$id" --threads "$TPC" ${SILVA_TRAINSET:+--reference "$SILVA_TRAINSET"} \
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

  # Merge, keeping exactly one header. The glob must exclude the per-chunk provenance files, which share
  # the stage1_chunk* prefix and would otherwise be concatenated into the data table as extra rows.
  first=1
  : > "$OUTDIR/stage1_all.tsv"
  for t in "$OUTDIR/stage1"/stage1_chunk*.tsv; do
    case "$t" in *.provenance.tsv) continue ;; esac
    if [ "$first" -eq 1 ]; then cat "$t" >> "$OUTDIR/stage1_all.tsv"; first=0
    else tail -n +2 "$t" >> "$OUTDIR/stage1_all.tsv"; fi
  done
  [ "$first" -eq 0 ] || { echo "FATAL: no stage 1 chunk tables matched for merge" >&2; exit 1; }
fi

N_S1=$(( $(wc -l < "$OUTDIR/stage1_all.tsv") - 1 ))
# A feature lost between input and stage 1 would silently shrink every downstream denominator.
[ "$N_S1" -eq "$N_INPUT" ] || { echo "FATAL: stage 1 returned $N_S1 rows for $N_INPUT input features" >&2; exit 1; }
echo "pipeline: stage 1 reconciled $N_S1 / $N_INPUT"
fi

if [ "$STAGE1_ONLY" -eq 1 ]; then
  echo "pipeline: --stage1-only, stopping after stage 1. Merge shards, then rerun with --from-stage1."
  { printf 'pipeline\tlactotypedb_workflow_step1_only\n'
    printf 'input\t%s\n' "$(readlink -f "$INPUT")"
    printf 'input_features\t%s\n' "$N_INPUT"
    printf 'stage1_rows\t%s\n' "$N_S1"
    printf 'chunks\t%s\n' "$CHUNKS"
    printf 'host\t%s\n' "$(hostname)"
    printf 'rscript_resolved\t%s\n' "$RSCRIPT"
    printf 'elapsed_seconds\t%s\n' "$(( $(date +%s) - START ))"
  } > "$OUTDIR/stage1_only.provenance.tsv"
  echo "pipeline: stage 1 done in $(( $(date +%s) - START ))s -> $OUTDIR/stage1_all.tsv"
  exit 0
fi

## ------------------------------------------------------------------ stage 2
"$BIN/stage2_ruleout.sh" --stage1 "$OUTDIR/stage1_all.tsv" --fasta "$INPUT" \
    --outdir "$OUTDIR/stage2" --jobs "$S2JOBS" --env "$ENVNAME"

## ------------------------------------------------------------------ stage 3
# Stage 3 takes its sequences from the ORIENTED stage-2 file, not from the raw input. Its candidate
# set is the stage-2 not_assigned subset, which is a subset of in_family, so the oriented file covers every
# sequence it needs. Passing "$INPUT" here would hand stage 3 un-oriented sequences and silently reinstate
# the plus-strand-only defect in the chimera, multi-copy, conspecific and type-strain identity searches, none of
# which can be repaired by a flag (--uchime_denovo takes no --strand option).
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
  # A run from an adopted stage 1 table records that table, because its batching is not this run's.
  if [ -n "$FROM_STAGE1" ]; then
    printf 'stage1_adopted\t%s\n' "$(readlink -f "$FROM_STAGE1")"
    printf 'stage1_adopted_sha256\t%s\n' "$(sha256sum < "$OUTDIR/stage1_all.tsv" | cut -d' ' -f1)"
  else
    printf 'chunks\t%s\n' "$CHUNKS"
    printf 'threads_per_chunk\t%s\n' "$TPC"
  fi
  printf 'host\t%s\n' "$(hostname)"
  printf 'rscript_resolved\t%s\n' "$RSCRIPT"
  printf 'unassigner_env\t%s\n' "$ENVNAME"
  printf 'elapsed_seconds\t%s\n' "$(( $(date +%s) - START ))"
} > "$OUTDIR/pipeline.provenance.tsv"
# A run from an adopted stage 1 table runs no stage 1, so a stage 1 record in its folder is an earlier
# run's and is left out.
S1_PROV=()
[ -n "$FROM_STAGE1" ] || S1_PROV=("$OUTDIR"/stage1/*.provenance.tsv)
for p in "${S1_PROV[@]+"${S1_PROV[@]}"}" "$OUTDIR"/stage2/stage2.provenance.tsv "$OUTDIR"/stage3/stage3.provenance.tsv; do
  [ -s "$p" ] && { printf '\n# %s\n' "$(basename "$p")" >> "$OUTDIR/pipeline.provenance.tsv"; cat "$p" >> "$OUTDIR/pipeline.provenance.tsv"; }
done

echo "pipeline: complete in $(( $(date +%s) - START ))s -> $OUTDIR/pipeline_summary.tsv"
