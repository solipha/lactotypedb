#!/usr/bin/env bash
# One Unassigner comparison cell at the constant rate, which is Tanes 2024's default and is reached
# by not passing --ref_mismatch_positions.
#
# The cell is atomic and idempotent. Given an explicit query, reference, output directory and
# threshold, it runs one documented invocation. Every comparison cell (460 self-test and LTP matrix,
# both axes, both thresholds) goes through this function, so the invocation has one definition.
#
# The cell is safe to run concurrently. --type_strain_fasta does not download, and each reference's
# .udb is pre-built and reused (ani.py:141), so a shared read-only reference is never written and
# two cells cannot race on it.
#
#   $1 query   $2 reference fasta   $3 output dir   $4 threshold ("soft" -> --soft_threshold, else hard)
#
# Memory-aware admission. False-novelty cells (10,329 conspecific queries) peak at about 20 GB
# each. Each cell waits for >=20 GB free before it starts, so a driver may over-subscribe -P and the
# cells self-throttle to a memory-safe count rather than racing to an OOM.
set -u
q="$1"; ref="$2"; outdir="$3"; thr="${4:-hard}"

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

if [ -s "$outdir/unassigner_output.tsv" ] && [ -f "$outdir/EXIT_0" ]; then echo "skip $outdir"; exit 0; fi
[ -f "$q" ]   || { echo "MISSING_QUERY $q";   exit 2; }
[ -f "$ref" ] || { echo "MISSING_REF $ref";   exit 2; }
mkdir -p "$outdir"

# admission control: wait (up to ~20 min) for memory headroom before the heavy step
for _ in $(seq 1 240); do
  [ "$(free -m | awk '/Mem:/{print $7}')" -ge 20000 ] && break
  sleep 5
done

soft=""; [ "$thr" = soft ] && soft="--soft_threshold"
printf 'unassign %s --type_strain_fasta %s --output_dir %s %s   # constant-rate (Tanes default)\n' \
  "$q" "$ref" "$outdir" "$soft" > "$outdir/INVOCATION.txt"
/usr/bin/time -f '%e s  %M KB' -o "$outdir/TIME.txt" \
  unassign "$q" --type_strain_fasta "$ref" --output_dir "$outdir" --num_cpus 3 $soft \
  > "$outdir/stdout.log" 2> "$outdir/stderr.log"
rc=$?
rm -f "$outdir/unassigner_query_hits.txt"          # ~2.5 GB, no downstream reader
if [ "$rc" -eq 0 ] && [ -s "$outdir/unassigner_output.tsv" ]; then touch "$outdir/EXIT_0"; fi
echo "CELL $outdir EXIT=$rc $(tr '\n' ' ' < "$outdir/TIME.txt" 2>/dev/null)"
exit "$rc"
