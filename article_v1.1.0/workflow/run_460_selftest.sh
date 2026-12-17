#!/usr/bin/env bash
# Unassigner self-test on the 460-only Lactobacillaceae type-strain reference, for the three-method
# benchmark on the common 460 reference (Unassigner vs DADA2 vs IDTAXA). 40 cells:
#   {hard 0.975, soft 0.991} x {resolution, falsenovelty} x 10 regions.
#
# The constant mismatch-rate model is Tanes 2024's default, so --ref_mismatch_positions is not
# passed. The variable-rate model changed no misassignment call on this family
# (supplementary_comparison.tsv), and its only faithful training pool (Greengenes, Tanes
# Supplement) is outdated. The threshold is the one parameter varied across cells. Both values are
# documented defaults in Tanes 2024 p.5 (hard 0.975, soft 0.991 half-maximum), and --threshold is
# not passed, so the tool applies its own.
#
# resolution   : classify each type strain's own region against the 460 -> can 16S resolve it to itself?
# falsenovelty : classify the 10,329 ANI>=95 conspecifics; the scorers read the 9,952 non-type ones
#                conspecific_benchmark.tsv marks, each against its closest type genome's species ->
#                is the true species in the compatible set, or is it wrongly ruled out (false novelty)?
#
# Flag choices. --type_strain_fasta is the only flag that never downloads
# (command.py:102). --db_dir fetches a dead LTP URL, which writes 0 bytes over the reference, so it
# is not used. Each cell copies the reference into its own writable directory, so concurrent jobs
# do not race on the shared .udb.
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

CLS="${LTDB_CLASSIFIER_OUT:-$REPO/outputs/classifier}"
REF_DEPOSIT="$CLS/db/unassigner_species.fasta"   # frozen 460, never handed to the tool
OUR_SHA=8ae9c7dacbf5161e301153486e461e82559ece74202b48d77ac5b110c77b136b
TS_REG="$CLS/regions"                            # 460 type-strain regions
CS_FULL="$CLS/validation/family_conspecifics.fasta"
CS_REG="$CLS/validation/conspecific_regions"     # 10,329 conspecific regions
OUT=${OUT:-${LTDB_MATRIX_OUT:-~/b2_out_local}}
OUT=${OUT/#\~/$HOME}
JOBS=${JOBS:-20}
CPUS=${CPUS:-3}   # unassign is single-threaded per cell (only vsearch --threads); more CELLS, not CPUs

# --- preflight, able to FAIL (the row-validation fix must be the running build) ---------
ltdb_check_vsearch "$(command -v vsearch)" > /dev/null || exit 1
python - <<'PY' || exit 1
import os, sys, unassigner
p = os.path.join(os.path.dirname(unassigner.__file__), "align.py")
sys.exit(0 if "_rows_are_trustworthy" in open(p).read() else "FATAL: unassigner is NOT row-validation-patched")
PY
got=$(sha256sum "$REF_DEPOSIT" | cut -d' ' -f1)
[ "$got" = "$OUR_SHA" ] || { echo "FATAL: 460 reference sha $got != $OUR_SHA"; exit 1; }
echo "preflight OK: vsearch 2.31.x, unassigner row-validation-patched, 460 ref sha $(echo "$got" | cut -c1-8)"

rm -rf "$OUT"; mkdir -p "$OUT"
LEVELS="full_length $(tail -n +2 "$REPO/workflow/primers.tsv" | cut -f1 | tr '\n' ' ')"
echo "levels: $LEVELS"
echo "out   : $OUT"

run_cell() {
  local cfg="$1" axis="$2" lvl="$3"
  local d="$OUT/$cfg/$axis/$lvl"
  mkdir -p "$d/ref"
  cp "$REF_DEPOSIT" "$d/ref/unassigner_species.fasta"; chmod 644 "$d/ref/unassigner_species.fasta"
  local q
  if [ "$axis" = resolution ]; then
    [ "$lvl" = full_length ] && q="$d/ref/unassigner_species.fasta" || q="$TS_REG/$lvl.fasta"
  else
    [ "$lvl" = full_length ] && q="$CS_FULL" || q="$CS_REG/$lvl.fasta"
  fi
  [ -f "$q" ] || { echo "CELL $cfg/$axis/$lvl QUERY_MISSING $q"; return 1; }
  local soft=""; [ "$cfg" = soft ] && soft="--soft_threshold"
  # Constant mismatch rate, so --ref_mismatch_positions is not passed.
  # shellcheck disable=SC2086
  unassign "$q" --type_strain_fasta "$d/ref/unassigner_species.fasta" --output_dir "$d/out" \
      --num_cpus "$CPUS" --verbose $soft > "$d/run.log" 2>&1
  local rc=$?
  [ $rc -eq 0 ] && [ -s "$d/out/unassigner_output.tsv" ] && touch "$d/out/EXIT_0"
  echo "CELL $cfg/$axis/$lvl EXIT=$rc QUERIES=$(grep -c '^>' "$q")"
  return $rc
}
export -f run_cell
export OUT REF_DEPOSIT TS_REG CS_FULL CS_REG CPUS

for cfg in hard soft; do for axis in resolution falsenovelty; do for lvl in $LEVELS; do
  echo "$cfg $axis $lvl"
done; done; done | xargs -P "$JOBS" -n 3 bash -c 'run_cell "$0" "$1" "$2"' 2>&1 | tee "$OUT/cells.log"

echo
echo "=== 460 self-test cells: $(grep -c '^CELL' "$OUT/cells.log") of 40 ; non-zero exits: $(grep -c 'EXIT=[^0]' "$OUT/cells.log") ==="
final=$(sha256sum "$REF_DEPOSIT" | cut -c1-8)
echo "deposited 460 reference intact after run? $final (want 8ae9c7da)"
[ "$final" = "8ae9c7da" ] || { echo "FATAL: reference changed during the run"; exit 1; }
