#!/usr/bin/env bash
# Bring the amplicon workflow to a database release.
#
#   bash workflow/build_references.sh [RELEASE]
#
# RELEASE is a folder of outputs/: the date a live build wrote, such as 2026-12-17, or a version. Without it the
# release of this repository is used. Run it in the environment ltdb_classifier, after the database build, which
# leaves the type genomes in data/genomes/. classify_amplicons.sh then works with that release.
#
# The set of further genomes' 16S sequences (outputs/classifier/validation/) does not depend on the release.
set -euo pipefail
case "${1:-}" in -h|--help) awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "${BASH_SOURCE[0]}"; exit 0 ;; esac
cd "$(dirname "${BASH_SOURCE[0]}")/.."
RELEASE="${1:-$(python -c 'import sys; sys.path.insert(0, "src"); import version; print(version.VERSION)')}"
REL="outputs/$RELEASE"; CL=outputs/classifier
[ -s "$REL/RUN.json" ] || { echo "FATAL: no finished database build at $REL" >&2; exit 1; }
[ -d data/genomes ] || { echo "FATAL: no data/genomes/. The 16S copies of the type genomes are cut from it." >&2; exit 1; }
command -v trimragged > /dev/null || { echo "FATAL: trimragged is not on PATH. Run: conda activate ltdb_classifier" >&2; exit 1; }

# Its name is written back at the end. Until then classify_amplicons.sh stops, so half an update is never used.
rm -f "$CL/release.txt"
python workflow/build_reference.py "$RELEASE"
python workflow/pipeline/build_multicopy_reference.py --operons "$REL/tables/operons.csv" --genomes data/genomes \
  --quarantine "$REL/tables/qc_contaminated_genomes.csv" --out workflow/refs/multicopy_rrn.fasta
python workflow/extract_region.py --input "$CL/db/unassigner_species.fasta" --out_dir "$CL/regions"
echo "$RELEASE" > "$CL/release.txt"
echo "done. The amplicon workflow now uses $REL"
