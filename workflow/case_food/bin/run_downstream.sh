#!/usr/bin/env bash
# The case-specific tail: the nearest-relative step and the row tables. The four classification
# steps are `workflow/classify_amplicons.sh`, whose output this script reads.
#
#   bash bin/run_downstream.sh --results <classify_amplicons outdir> --queries <build_queries outdir>
#
# --results is what `classify_amplicons.sh --outdir` wrote, holding run/ and rank_calls/.
# --queries is what `build_queries.py` wrote, holding queries_occurrences.tsv and feat_region.tsv.
# Both default to outputs/ beside this script. Every reference resolves from the repository.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CASE="$(cd "$HERE/.." && pwd)"
# shellcheck disable=SC1091
source "$CASE/../pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$HERE")" || exit 1

RESULTS="$CASE/outputs/results"
QUERIES="$CASE/outputs/queries"
PY="${LTDB_PYTHON:-python}"
while [ $# -gt 0 ]; do
  case "$1" in
    --results) RESULTS=$2; shift 2 ;;
    --queries) QUERIES=$2; shift 2 ;;
    --python)  PY=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

RUN="$RESULTS/run"
RANK="$RESULTS/rank_calls"
ROWS="$RESULTS/rows"
REF="$REPO/outputs/classifier/db/unassigner_species.fasta"
OCC="$QUERIES/queries_occurrences.tsv"
FEATREGION="$QUERIES/feat_region.tsv"

command -v "$PY" >/dev/null 2>&1 || {
  echo "FATAL: no python at '$PY'. Activate the workflow environment" >&2
  echo "       (conda activate ltdb_classifier) or pass --python." >&2; exit 1; }
for f in "$RUN/stage3/stage3_fate.tsv" "$RANK/feature_rank_calls.tsv" "$OCC" "$FEATREGION" "$REF"; do
  [ -s "$f" ] || { echo "FATAL: a required input is missing or empty: $f" >&2
                   echo "       Run build_queries.py, then classify_amplicons.sh, then this." >&2
                   exit 1; }
done

# The region is read from the query set's own table rather than restated here. It is a property of
# the study's protocol, and a second statement of it could disagree with the one classified.
REGION=$(awk -F'\t' 'NR>1{print $2}' "$FEATREGION" | sort -u)
[ "$(printf '%s\n' "$REGION" | wc -l)" -eq 1 ] || {
  echo "FATAL: $FEATREGION names more than one region: $REGION" >&2; exit 1; }
echo "region: $REGION"

echo
echo "=== 1. nearest described type strain of every candidate"
"$PY" "$HERE/nearest_type_strain.py" \
  "$RUN/stage3" "$REF" "$REGION" "$RUN/stage3/nearest_type_strain.tsv"

echo
echo "=== 2. row tables"
"$PY" "$HERE/build_rows.py" "$RUN" "$RANK" "$RUN/stage3/nearest_type_strain.tsv" "$OCC" "$ROWS"

echo
echo "done. The result is $ROWS/"
ls -1 "$ROWS"

# Figures are drawn elsewhere, from these tables. The figure scripts import a style module from a
# separate project outside this repository. The tables above are the result of the worked example
# and are complete without them.
