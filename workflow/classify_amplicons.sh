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
# run emits. The region names the primer-defined window those sequences span, and it decides which
# per-region fallback set applies.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# The repository root is found by marker, not by counting parents. This script is read from two
# locations at different depths, the working tree and the deposited copy, so a fixed count is right
# in one and silently wrong in the other.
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

# Every reference steps 2 to 4 read comes from this repository. Named here rather than asked of the
# caller, because a user who has to supply five paths will eventually supply the wrong one.
REFERENCE="$REPO/outputs/classifier/db/unassigner_species.fasta"
CONSPECIFIC="$REPO/outputs/classifier/validation/family_conspecifics.fasta"
MULTICOPY="$HERE/refs/multicopy_rrn.fasta"
# The release root is read from src/version.py, its single definition, so the fallback inserts and
# the ledger naming the abstained type strains resolve from the same release.
RELEASE="$REPO/$(python -c 'import sys; sys.path.insert(0, sys.argv[1]); import version; print(version.OUTPUT_ROOT)' "$REPO/src")"
FALLBACK="$RELEASE/regions/fallback"
ABSTAINING="$RELEASE/tables/database_ledger.csv"
for p in "$REFERENCE" "$MULTICOPY" "$ABSTAINING"; do
  [ -s "$p" ] || { echo "FATAL: a reference this workflow needs is missing: $p" >&2
                   echo "       Build the release first, or fetch the deposit." >&2; exit 1; }
done

mkdir -p "$OUTDIR"
RUN="$OUTDIR/run"; RANK="$OUTDIR/rank_calls"

# The per-feature region table. Region is a property of the study's protocol, so it is written once
# from the value the caller states rather than inferred per sequence.
FEATREGION="$OUTDIR/feat_region.tsv"
{ printf 'feat_id\tregion\n'
  grep '^>' "$INPUT" | sed 's/^>//' | awk -v r="$REGION" '{print $1 "\t" r}'
} > "$FEATREGION"
echo "region: $REGION for $(( $(wc -l < "$FEATREGION") - 1 )) variant(s)"

CHIM="$OUTDIR/chimera"; CHIMERA_ARGS=()
if [ -n "$SEQTAB" ]; then
  [ -s "$SEQTAB" ] || { echo "FATAL: --seqtab was supplied but is missing or empty: $SEQTAB" >&2; exit 1; }
  echo
  echo "=== step 3a, the chimera screen, over every variant of the study"
  rm -rf "$CHIM"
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

echo
echo "done. The result is $RANK/feature_rank_calls.tsv"
