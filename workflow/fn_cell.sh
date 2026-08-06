#!/usr/bin/env bash
# One false-novelty cell. A completed cell is skipped, so the script is idempotent.
# --type_strain_fasta is the only reference flag that cannot download over the reference
# (command.py:98-100). The constant rate is the paper's default, reached by not passing
# --ref_mismatch_positions.
#
# The hits file is deleted after each cell. It has no downstream reader, and at roughly 2.5 GB
# each, 16 of them occupy about 40 GB of scratch.
set -u
ref="$1"; region="$2"; ncpu="${3:-8}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$HERE")" || exit 1
CLS="${LTDB_CLASSIFIER_OUT:-$REPO/outputs/classifier}"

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
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "${ENV_NAME:-ltdb_classifier}"

REFS="$CLS/refs_matrix"
V="$CLS/validation"
OUT=${OUT:-${LTDB_LTP_RAW:-$HOME/unassigner_ltp_raw}/matrix_fn}   # where unified_score reads; SOFT -> matrix_fn_soft
db="$REFS/$ref/unassigner_species.fasta"
# full_length's conspecifics are the un-region-extracted set (what unified_score uses for full_length);
# the region extracts live in conspecific_regions/. Same rule both places, so they cannot diverge.
if [ "$region" = "full_length" ]; then q="$V/family_conspecifics.fasta"; else q="$V/conspecific_regions/${region}.fasta"; fi
cell="$OUT/${ref}__constant__${region}"

if [ -s "$cell/unassigner_output.tsv" ] && [ -f "$cell/EXIT_0" ]; then echo "skip $ref $region"; exit 0; fi
[ -f "$q" ]  || { echo "MISSING_QUERY $q"; exit 2; }
[ -f "$db" ] || { echo "MISSING_REF $db"; exit 2; }
mkdir -p "$cell"
soft=""; [ -n "${SOFT:-}" ] && soft="--soft_threshold"   # hard 0.975 (default) or soft 0.991 (both Tanes 2024 p.5)
printf 'unassign %s --type_strain_fasta %s --num_cpus %s --output_dir %s %s\n' "$q" "$db" "$ncpu" "$cell" "$soft" > "$cell/INVOCATION.txt"
/usr/bin/time -f '%e s  %M KB' -o "$cell/TIME.txt" \
  unassign "$q" --type_strain_fasta "$db" --num_cpus "$ncpu" --output_dir "$cell" $soft \
  > "$cell/stdout.log" 2> "$cell/stderr.log"
rc=$?
rm -f "$cell/unassigner_query_hits.txt"
if [ $rc -eq 0 ]; then touch "$cell/EXIT_0"; echo "ok $ref $region $(tr '\n' ' ' < "$cell/TIME.txt")";
else echo "FAIL $ref $region rc=$rc :: $(tail -1 "$cell/stderr.log")"; fi
