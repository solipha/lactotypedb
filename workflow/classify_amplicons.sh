#!/usr/bin/env bash
# Classify amplicon sequence variants against LactoTypeDB, end to end.
#
#   bash classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/ \
#        --seqtab counts.tsv
#
# One entry point for the four steps. Every reference it needs apart from the SILVA v138.2 training
# set is in this repository, resolved from the release under outputs/, so the arguments are the
# query set, its amplicon region, where to write, and the study's per-sample read counts. Step 1
# reads the training set from ~/databases/SILVA/, or from the path --silva-trainset gives, and stops
# unless its md5 matches the pin.
#
#   step 1  family and genus     dada2::assignTaxonomy against SILVA
#   step 2  species rule-out     unassign against LactoTypeDB
#   step 3  artefact cascade     a per-sample de novo chimera screen over every variant, then
#                                ordered vsearch searches of the empty sets, then de novo clustering
#   step 4  reported rank        one rule over the output of steps 2 and 3
#
# --seqtab is a long table with the columns sample, sequence and count, holding every variant the
# study observed in every sample, inside the family and outside it. Without it the chimera screen is
# not applied, and the chimera columns of every output row read not_applied. --chimera-jobs sets
# how many samples the screen tests at once (default 8).
#
# Any other option is passed to pipeline/run_pipeline.sh, among them --chunks, --threads-per-chunk
# and --silva-trainset.
#
# The outputs are tables. `rank_calls/feature_rank_calls.tsv` is the result, one reported rank per
# variant; `rank_calls/rank_outcome_summary.tsv` and `rank_outcome_by_region.tsv` are its totals;
# the per-step tables under the run directory record what each step decided. Figures are not built
# here.
#
# The query set is one representative sequence per amplicon sequence variant, as a dada2 denoising
# run emits, without primers. The region names the primer-defined window those sequences span, and it
# decides which per-region fallback set applies. pipeline/read_input.py checks both before step 1.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# The repository root is the nearest parent folder that holds src/version.py.
REPO="$HERE"
while [ ! -f "$REPO/src/version.py" ]; do
  parent="$(dirname "$REPO")"
  [ "$parent" = "$REPO" ] && { echo "FATAL: cannot find the repository root above $HERE" >&2
                               echo "       Expected an ancestor holding src/version.py." >&2
                               exit 1; }
  REPO="$parent"
done

INPUT=""; REGION=""; OUTDIR=""; SEQTAB=""; CHIMERA_JOBS=8; EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --input)  INPUT=$2; shift 2 ;;
    --region) REGION=$2; shift 2 ;;
    --outdir) OUTDIR=$2; shift 2 ;;
    --seqtab) SEQTAB=$2; shift 2 ;;
    --chimera-jobs) CHIMERA_JOBS=$2; shift 2 ;;
    # Steps 3 and 4 must read one call table and one region map. This script passes both steps the
    # ones it writes, from --seqtab and --region, so a table or map supplied here would reach step 3
    # alone.
    --chimera-calls|--chimera-calls=*)
      echo "FATAL: --chimera-calls is set by this script from --seqtab. Pass the study's per-sample" >&2
      echo "       read counts with --seqtab." >&2
      exit 2 ;;
    --featregion|--featregion=*)
      echo "FATAL: --featregion is written by this script from --region. Give the region with" >&2
      echo "       --region." >&2
      exit 2 ;;
    --help|-h)
      awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) EXTRA+=("$1"); shift ;;          # anything else is passed through to the pipeline
  esac
done
[ -n "$INPUT" ] && [ -n "$REGION" ] && [ -n "$OUTDIR" ] || {
  echo "usage: bash classify_amplicons.sh --input <queries.fasta> --region <V3-V4> --outdir <dir>" >&2
  echo "       [--seqtab <per-sample read counts>] [--chimera-jobs 8]; without --seqtab the chimera" >&2
  echo "       screen is not applied" >&2
  echo "       any further argument is passed through to pipeline/run_pipeline.sh" >&2
  exit 1; }
[ -s "$INPUT" ] || { echo "FATAL: no such query set, or it is empty: $INPUT" >&2; exit 1; }
[ -z "$SEQTAB" ] || [ -s "$SEQTAB" ] || {
  echo "FATAL: --seqtab was supplied but is missing or empty: $SEQTAB" >&2; exit 1; }
# A region the release holds no file for would leave the fallback search out without a message.
REGIONS="$(tail -n +2 "$REPO/src/primers.tsv" | cut -f1 | paste -sd' ')"
[[ " $REGIONS " == *" $REGION "* ]] || {
  echo "FATAL: --region $REGION is not one of: $REGIONS" >&2; exit 1; }

# Every reference steps 2 to 4 read comes from this repository and is named here, so a run needs no paths.
REFERENCE="$REPO/outputs/classifier/db/unassigner_species.fasta"
CONSPECIFIC="$REPO/outputs/classifier/validation/family_conspecifics.fasta"
MULTICOPY="$HERE/refs/multicopy_rrn.fasta"
# The fallback inserts and the ledger naming the abstained type strains come from the database release the
# references were built from.
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
RELEASE="$(ltdb_release_dir "$REPO")" || exit 1
FALLBACK="$RELEASE/regions/fallback"
ABSTAINING="$RELEASE/tables/database_ledger.csv"
for p in "$REFERENCE" "$MULTICOPY" "$ABSTAINING"; do
  [ -s "$p" ] || { echo "FATAL: a reference this workflow needs is missing: $p" >&2
                   echo "       Build the release first, or fetch the deposit." >&2; exit 1; }
done
# The environments and the SILVA file are looked for first, because the chimera screen before step 1 can take long.
command -v vsearch > /dev/null || { echo "FATAL: vsearch is not on PATH. Run: conda activate ltdb_classifier" >&2; exit 1; }
bash "$HERE/pipeline/run_pipeline.sh" --check "${EXTRA[@]+"${EXTRA[@]}"}"

RUN="${OUTDIR:?}/run"; RANK="$OUTDIR/rank_calls"; CHIM="$OUTDIR/chimera"; LOCK="$OUTDIR/.lock"; CHIMERA_ARGS=()
mkdir -p "$OUTDIR"
exec 9> "$LOCK"
flock -n 9 || { echo "FATAL: another run is writing to $OUTDIR. Give each run a folder of its own." >&2; exit 1; }
# The run works on its own copies of the two files. A file that is refused leaves no folder and no change behind.
python "$HERE/pipeline/read_input.py" --input "$INPUT" --region "$REGION" --regions "$RELEASE/regions/reference" \
  ${SEQTAB:+--seqtab "$SEQTAB"} --out "$RUN" || { rm -f "$LOCK"; rmdir "$OUTDIR" 2> /dev/null || true; exit 1; }
INPUT="$RUN/queries.fasta"; FEATREGION="$RUN/feat_region.tsv"; SEQTAB="${SEQTAB:+$RUN/seqtab.tsv}"
# A run that stops must not leave the results of an earlier run as if they were its own.
rm -rf "$RANK" "$CHIM"

if [ -n "$SEQTAB" ]; then
  echo
  echo "=== step 3a, the chimera screen, over every variant of the study"
  python "$HERE/pipeline/chimera_screen.py" --seqtab "$SEQTAB" --queries "$INPUT" \
    --outdir "$CHIM" --vsearch "$(command -v vsearch)" --jobs "$CHIMERA_JOBS"
  CHIMERA_ARGS=(--chimera-calls "$CHIM/chimera_calls.tsv" --abundance "$CHIM/query_abundance.tsv")
else
  echo
  echo "WARNING: no --seqtab supplied. The chimera screen is not applied, so a chimera with an empty"
  echo "         compatible set reaches step 4 as an undescribed candidate. The chimera columns of"
  echo "         every output row read not_applied."
fi

echo
echo "=== steps 1 to 3"
bash "$HERE/pipeline/run_pipeline.sh" \
  --input "$INPUT" --outdir "$RUN" \
  --multicopy "$MULTICOPY" \
  ${CONSPECIFIC:+--conspecific "$CONSPECIFIC"} \
  ${FALLBACK:+--fallback "$FALLBACK"} \
  --abstaining "$ABSTAINING" \
  --featregion "$FEATREGION" \
  "${CHIMERA_ARGS[@]+"${CHIMERA_ARGS[@]}"}" \
  "${EXTRA[@]+"${EXTRA[@]}"}"

echo
echo "=== step 4, the reported rank"
rm -rf "$RANK"
python "$HERE/classify_features_by_rank.py" \
  --stage1 "$RUN/stage1_all.tsv" \
  --stage2 "$RUN/stage2/stage2_summary.tsv" \
  --stage3 "$RUN/stage3/stage3_fate.tsv" \
  --filter-g "$RUN/stage3/filter_g.matched.tsv" \
  --feat-region "$FEATREGION" \
  ${SEQTAB:+--chimera-calls "$CHIM/chimera_calls.tsv"} \
  --out "$RANK"
rm -f "$LOCK"

echo
echo "done. The result is $RANK/feature_rank_calls.tsv"
