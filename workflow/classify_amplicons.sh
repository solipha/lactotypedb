#!/usr/bin/env bash
# Classify amplicon sequence variants against LactoTypeDB, end to end.
#
#   bash classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/
#
# One entry point for the four steps. Every reference it needs is in this repository, resolved from
# the release under outputs/, so the only arguments are the query set, its amplicon region and where
# to write.
#
#   step 1  family and genus     dada2::assignTaxonomy against SILVA
#   step 2  species rule-out     unassign against LactoTypeDB
#   step 3  artefact cascade     ordered vsearch searches, then de novo clustering
#   step 4  reported rank        one rule over the output of steps 2 and 3
#
# The outputs are tables. `rank_calls/feature_rank_calls.tsv` is the result, one reported rank per
# variant; `rank_calls/rank_outcome_summary.tsv` and `rank_outcome_by_region.tsv` are its totals;
# the per-step tables under the run directory record what each step decided. Figures are not built
# here.
#
# The query set is one representative sequence per amplicon sequence variant, as a dada2 denoising
# run emits. The region names the primer-defined window those sequences span, and it decides which
# per-region fallback set and which collapse groups apply.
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

INPUT=""; REGION=""; OUTDIR=""; EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --input)  INPUT=$2; shift 2 ;;
    --region) REGION=$2; shift 2 ;;
    --outdir) OUTDIR=$2; shift 2 ;;
    --help|-h)
      sed -n '2,20p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) EXTRA+=("$1"); shift ;;          # anything else is passed through to the pipeline
  esac
done
[ -n "$INPUT" ] && [ -n "$REGION" ] && [ -n "$OUTDIR" ] || {
  echo "usage: bash classify_amplicons.sh --input <queries.fasta> --region <V3-V4> --outdir <dir>" >&2
  echo "       any further argument is passed through to pipeline/run_pipeline.sh" >&2
  exit 1; }
[ -s "$INPUT" ] || { echo "FATAL: no such query set, or it is empty: $INPUT" >&2; exit 1; }

# Every reference comes from this repository. Named here rather than asked of the caller, because a
# user who has to supply five paths will eventually supply the wrong one.
REFERENCE="$REPO/outputs/classifier/db/unassigner_species.fasta"
CONSPECIFIC="$REPO/outputs/classifier/validation/family_conspecifics.fasta"
MULTICOPY="$HERE/refs/multicopy_rrn.fasta"
FALLBACK="$REPO/outputs/v1.0.0/regions/fallback"
for p in "$REFERENCE" "$MULTICOPY"; do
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

echo
echo "=== steps 1 to 3"
bash "$HERE/pipeline/run_pipeline.sh" \
  --input "$INPUT" --outdir "$RUN" \
  --multicopy "$MULTICOPY" \
  ${CONSPECIFIC:+--conspecific "$CONSPECIFIC"} \
  ${FALLBACK:+--fallback "$FALLBACK"} \
  --featregion "$FEATREGION" \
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
  --out "$RANK"

echo
echo "done. The result is $RANK/feature_rank_calls.tsv"
