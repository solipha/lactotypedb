#!/usr/bin/env bash
# Build the Zenodo source archive reproducibly.
#
#     bash src/package_zenodo.sh
#
# The inclusion set, the member order, the ownership and the mtime are all fixed here, so the
# archive is a function of the repository content alone. An archive assembled without them
# records nothing about what went into it, and embeds its build time in every member mtime and in
# the gzip header, so a rebuild of identical content produces different bytes.
#
# Inclusion set. Everything git tracks, plus the two classifier-format reference files. The genome
# assemblies and the PGAP payload are gitignored and ship as the separate genomes archive.
# ZENODO_MANIFEST.md states why each is where it is.
#
# The classifier files are tracked, so naming them here adds nothing to the inclusion set. They
# are named so the loop below stops the build when either is missing. ZENODO_MANIFEST.md states
# that the deposit carries them, and the workflow's step 2 cannot run without them.
set -euo pipefail

cd "$(dirname "$0")/.."
REPO="$PWD"
VERSION="v1.0.0"
PREFIX="lactotypedb-${VERSION}"
OUT="${HOME}/lactotypedb_zenodo_deposit"
# Fixed, so the archive is byte-reproducible. This is the frozen source snapshot date, which is the
# date the content is a function of, not the date the tar was run.
MTIME="2026-07-11 00:00:00Z"

EXTRA=(
  "outputs/classifier/db/unassigner_species.fasta"
  "outputs/classifier/canonical_species.tsv"
)

for f in "${EXTRA[@]}"; do
  [[ -f "$f" ]] || { echo "FAIL: $f is missing; the manifest says the deposit carries it" >&2; exit 1; }
done

LIST="$(mktemp)"
trap 'rm -f "$LIST"' EXIT
{ git ls-files; printf '%s\n' "${EXTRA[@]}"; } | sort -u > "$LIST"

# No genome or PGAP payload may reach the source archive; they are the separate genomes archive.
if grep -qE '^(data/genomes/|data/pgap/)' "$LIST"; then
  echo "FAIL: genome or PGAP payload in the source inclusion set" >&2; exit 1
fi

N=$(wc -l < "$LIST")
echo "inclusion set: ${N} files ($(git ls-files | wc -l) tracked + ${#EXTRA[@]} named)"

mkdir -p "$OUT"
TAR="${OUT}/lactotypedb-${VERSION}-source.tar.gz"

# --sort=name pins member order; --mtime and --owner/--group pin the metadata;
# gzip -n keeps the build time out of the gzip header.
tar --create \
    --files-from="$LIST" \
    --transform="s,^,${PREFIX}/," \
    --sort=name \
    --mtime="$MTIME" \
    --owner=0 --group=0 --numeric-owner \
    --format=gnu \
    --file=- \
| gzip -9 -n > "$TAR"

echo "wrote ${TAR}"
echo "members: $(tar tzf "$TAR" | grep -vc '/$')"
echo "sha256:  $(sha256sum "$TAR" | cut -d' ' -f1)"
