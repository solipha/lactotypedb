#!/bin/bash
# Threshold-calibration campaign. Runs stackebrandtcurve on each RefSeq type-genome seed to emit
# (16S %id, ANI) pairs for every neighbour at or above 90% 16S identity, type and non-type alike.
# derive_threshold.py fits the family species boundary to the table this writes, and
# build_conspecifics.py selects the non-type conspecific set from the same campaign output.
#
# The campaign waits for the shared Lactobacillaceae 16S database that stackebrandt_build_db.py
# writes. It is resumable, so a seed whose output file is already non-empty is skipped.
set -u

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$HERE")" || exit 1

# The conda installation is found, not assumed. A hardcoded ~/miniconda3 fails on miniforge,
# mambaforge, or any system-wide install, and fails at `source` with no useful message.
if [ -n "${CONDA_EXE:-}" ] && [ -x "${CONDA_EXE}" ]; then
  CONDA_BASE="$("${CONDA_EXE}" info --base)"
elif command -v conda >/dev/null 2>&1; then
  CONDA_BASE="$(conda info --base)"
else
  echo "FATAL: conda is not on PATH and CONDA_EXE is not set." >&2
  exit 1
fi
[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || {
  echo "FATAL: no conda.sh under $CONDA_BASE/etc/profile.d/" >&2; exit 1; }
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "${ENV_NAME:-ltdb_classifier}"

REFSEQ_CACHE="${REFSEQ_CACHE:-$HOME/tools/refseq_cache}"
DATA="$REFSEQ_CACHE/refseq_data"
OUT="$REFSEQ_CACHE/sc_out"

# The seed roster is the RefSeq type-genome accession list the campaign was run over. It is not
# redistributed with this repository, so the path is an override with a named variable.
SEEDS="${LTDB_SEEDS:-$REPO/data/classifier/seeds.txt}"
[ -s "$SEEDS" ] || {
  echo "FATAL: seed roster missing or empty: $SEEDS" >&2
  echo "       Set LTDB_SEEDS to the RefSeq type-genome accession list, one accession per line." >&2
  exit 1; }
mkdir -p "$OUT"

# wait for the shared 16S DB (built once by stackebrandt_build_db.py)
while [ ! -f "$DATA/refseq_16S.fasta" ]; do sleep 60; done
echo "[$(date)] 16S DB ready: $(grep -c '^>' "$DATA/refseq_16S.fasta") seqs."

# Quarantined genomes are dropped from the seed set before any of them anchors a calibration
# curve. A 16S-contaminated genome anchoring a curve puts the contaminant's identities into the
# calibration. This stops when the quarantine gate has not run, because emit writes that table.
CLEAN_SEEDS="$OUT/seeds.clean.txt"
python "$REPO/workflow/filter_seeds.py" "$SEEDS" "$CLEAN_SEEDS" || exit 1
echo "[$(date)] starting campaign on $(wc -l < "$CLEAN_SEEDS") clean seeds."

n=0
while read -r acc; do
  n=$((n+1))
  outf="$OUT/${acc}_pctid_ani.txt"
  [ -s "$outf" ] && continue
  if stackebrandtcurve "$acc" --data-dir "$DATA" --output-file "$outf.tmp" \
       --num-threads 8 --multi-stage-search --seed 42 >> "$OUT/campaign.log" 2>&1; then
    mv "$outf.tmp" "$outf"
  else
    echo "[$(date)] FAILED $acc" >> "$OUT/campaign.log"
  fi
  [ $((n % 20)) -eq 0 ] && echo "[$(date)] $n seeds"
done < "$CLEAN_SEEDS"

# The calibration table is concatenated by iterating the clean seed list rather than by globbing
# *_pctid_ani.txt. A seed run before it was quarantined still has its cached output on disk, and a
# glob would re-admit it to the calibration.
first=""
while read -r acc; do f="$OUT/${acc}_pctid_ani.txt"; [ -s "$f" ] && { first="$f"; break; }; done < "$CLEAN_SEEDS"
if [ -n "$first" ]; then
  head -1 "$first" > "$OUT/calibration.tsv"
  while read -r acc; do f="$OUT/${acc}_pctid_ani.txt"; [ -s "$f" ] && tail -n +2 "$f"; done < "$CLEAN_SEEDS" >> "$OUT/calibration.tsv"
  echo "[$(date)] campaign done; pairs=$(( $(wc -l < "$OUT/calibration.tsv") - 1 ))" >> "$OUT/campaign.log"
fi
echo "campaign complete $(date)"
