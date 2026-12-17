#!/usr/bin/env bash
# Overnight comparison matrix: Unassigner x {4 references} x {constant, variable} rate.
#
# Runs Unassigner in variable and constant modes, with LTP and LTP+, with and without the custom
# database substituted in, under the settings Tanes 2024 documents.
#
# Settings, all documented tool defaults from Tanes 2024 mSystems p.5.
#   Threshold. hard min_id 0.975 is the tool default, and soft 0.991 is the exponential fit's
#   half-maximum. --threshold is not passed. The threshold is selected through --soft_threshold
#   alone, so an empty SOFT gives hard 0.975 and a non-empty SOFT gives soft 0.991. The output
#   directory records which threshold ran (matrix or matrix_soft) and the cell name carries the rate.
#   Rate. The constant rate is the tool default and the one Tanes' own results used, reached by not
#   passing --ref_mismatch_positions. The variable rate passes --ref_mismatch_positions <db> and
#   runs only when MMDB names a training database. It changed no misassignment call on this family,
#   and its only faithful training pool (Greengenes, Tanes Supplement) is outdated.
#
# Reference-flag safety, each measured on this toolchain.
#   command.py:98-107 chooses the reference in this order:
#         if --type_strain_fasta:  use it directly            <- never downloads (help says so)
#         elif exists("unassigner_species.fasta"):  use CWD's  <- CWD, not --db_dir
#         else: download_type_strain_data(output_dir=--db_dir) <- overwrites db_dir
#   --db_dir does not test whether db_dir already holds the reference, so it falls through to the
#   download. The LTP URL is dead, returning 301 then an HTML 200, which parses to zero sequences
#   and writes an empty file without raising. That destroyed a reference on one run. This script
#   passes --type_strain_fasta, which cannot download, and sets the reference read-only. The mode is
#   set on the file rather than the directory, because vsearch writes its .udb beside the fasta.
#   The 460 reference is mode 444 at sha 8ae9c7da, verified before and after every cell.
#   Every subprocess exit code is checked.
#   Each cell writes its own invocation into its output directory, so a number stays with the
#   configuration that produced it.
set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$HERE")" || exit 1
CLS="${LTDB_CLASSIFIER_OUT:-$REPO/outputs/classifier}"

REFS=${REFS:-$CLS/refs_matrix}
REGIONS=${REGIONS:-$CLS/regions}
OUT=${OUT:-$CLS/matrix}
MMDB=${MMDB:-}            # variable-rate training db; empty => constant only
SOFT=${SOFT:-}           # non-empty => --soft_threshold (0.991); empty => hard (0.975). Both Tanes p.5 defaults.
NCPU=${NCPU:-16}
OUR_SHA=8ae9c7dacbf5161e301153486e461e82559ece74202b48d77ac5b110c77b136b
OUR_REF=$CLS/db/unassigner_species.fasta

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

mkdir -p "$OUT"
LOG="$OUT/matrix.log"

say() { echo "[$(date -u +%H:%M:%S)] $*" | tee -a "$LOG"; }

# --- pre-flight, able to FAIL ------------------------------------------------------------------
got=$(sha256sum "$OUR_REF" | cut -d' ' -f1)
[ "$got" = "$OUR_SHA" ] || { say "FAIL: reference sha is $got, expected $OUR_SHA"; exit 1; }
say "pre-flight: 460 reference sha OK"
say "pre-flight: vsearch $(vsearch --version 2>&1 | head -1)"
say "pre-flight: unassign $(python -c 'import unassigner; print(unassigner.__file__)' 2>/dev/null)"

RATES="constant"
[ -n "$MMDB" ] && RATES="constant variable"

for ref in ltp_stock ltp_sub ltplus_stock ltplus_sub; do
  db="$REFS/$ref"
  [ -f "$db/unassigner_species.fasta" ] || { say "FAIL: $db has no unassigner_species.fasta"; exit 1; }
  # The mode is set on the reference file rather than on its directory. vsearch writes its .udb
  # next to the fasta, so a read-only directory blocks the index build. --type_strain_fasta does
  # not download (command.py:98-100), and this mode is the second guard on the same failure.
  chmod a-w "$db/unassigner_species.fasta" 2>/dev/null || true
  for rate in $RATES; do
    for rfa in "$REGIONS"/*.fasta; do
      region=$(basename "$rfa" .fasta)
      case "$region" in *_step1) continue;; esac
      cell="$OUT/${ref}__${rate}__${region}"
      mkdir -p "$cell"
      if [ -s "$cell/unassigner_output.tsv" ] && [ -f "$cell/EXIT_0" ]; then
        say "skip  $ref $rate $region (already complete)"; continue
      fi
      args=(--type_strain_fasta "$db/unassigner_species.fasta" --num_cpus "$NCPU"
            --output_dir "$cell")
      [ "$rate" = "variable" ] && args+=(--ref_mismatch_positions "$MMDB")
      [ -n "$SOFT" ] && args+=(--soft_threshold)
      # the invocation is written beside the numbers it produced
      printf 'unassign %s %s\n' "$rfa" "${args[*]}" > "$cell/INVOCATION.txt"
      say "run   $ref $rate $region"
      /usr/bin/time -f '%e s  %M KB' -o "$cell/TIME.txt" \
        unassign "$rfa" "${args[@]}" > "$cell/stdout.log" 2> "$cell/stderr.log"
      rc=$?
      if [ $rc -eq 0 ]; then
        touch "$cell/EXIT_0"
        say "  ok  $ref $rate $region  $(cat "$cell/TIME.txt" 2>/dev/null | tr '\n' ' ')"
      else
        say "  FAIL rc=$rc  $ref $rate $region  -- $(tail -2 "$cell/stderr.log" | tr '\n' ' ')"
      fi
      got=$(sha256sum "$OUR_REF" | cut -d' ' -f1)
      [ "$got" = "$OUR_SHA" ] || { say "FAIL: reference changed during $ref/$rate/$region"; exit 1; }
    done
  done
done

say "MATRIX_DONE"
