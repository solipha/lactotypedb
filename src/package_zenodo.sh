#!/usr/bin/env bash
# Build the Zenodo source archive reproducibly.
#
#     bash src/package_zenodo.sh
#
# The inclusion set, the member order, the ownership, the permission bits and the mtime are all
# fixed here, so the archive is a function of the repository content alone. An archive assembled
# without them records nothing about what went into it, and embeds its build time in every member
# mtime and in the gzip header, so a rebuild of identical content produces different bytes.
#
# Inclusion set. Everything git tracks, plus the two classifier-format reference files. The genome
# assemblies are gitignored and ship as the separate genomes archive. The PGAP annotations ship here,
# as the snapshot's pgap.tar. data/pgap/ holds the files the build unpacks from it.
# ZENODO_MANIFEST.md states why each is where it is.
#
# The classifier files are tracked, so naming them here adds nothing to the inclusion set. They
# are named so the loop below stops the build when either is missing. ZENODO_MANIFEST.md states
# that the deposit carries them, and the workflow's step 2 cannot run without them.
set -euo pipefail

cd "$(dirname "$0")/.."
REPO="$PWD"
# The repository release names the archive, and CITATION.cff's version field is its one definition.
# src/version.py names the database release the repository carries, which a release changing only
# code and documentation leaves as it is.
VERSION="$(sed -n 's/^version: *//p' CITATION.cff)"
[[ "$VERSION" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || {
  echo "FAIL: CITATION.cff carries no version of the form vX.Y.Z (read '${VERSION}')" >&2; exit 1; }
PREFIX="lactotypedb-${VERSION}"
# The archive is read from the working tree, so it equals the commit only where no tracked file
# differs from it.
[[ -z "$(git status --porcelain --untracked-files=no)" ]] || {
  echo "FAIL: tracked files differ from the commit. Commit or restore them before packaging." >&2
  exit 1; }
# The archive carries CITATION.cff, so the DOI there is this release's own Zenodo version DOI.
DOI="$(sed -n 's/^doi: *"\{0,1\}\([^"# ]*\)"\{0,1\}.*/\1/p' CITATION.cff)"
[[ "$DOI" =~ ^10\.5281/zenodo\.[0-9]+$ ]] || {
  echo "FAIL: CITATION.cff carries no Zenodo DOI (read '${DOI}'). Reserve the version DOI first." >&2
  exit 1; }
# The documents a reader meets first name the same release and DOI. The manifest's version-DOI line
# carries this DOI whole, and the DOI string occurs nowhere else in the manifest, even inside a
# longer DOI. The manifest also names the all-versions DOI and the earlier deposit's, so neither of
# those, nor a truncation of either, can stand in for it.
grep -q -F "**${VERSION}**" README.md \
  && grep -q -F "## ${VERSION}" CHANGELOG.md \
  && grep -q -F "repository release ${VERSION}" ZENODO_MANIFEST.md \
  && grep -q -F "Version DOI of ${VERSION}: \`${DOI}\`" ZENODO_MANIFEST.md \
  && [[ "$(grep -o -F "${DOI}" ZENODO_MANIFEST.md | wc -l)" -eq 1 ]] || {
  echo "FAIL: README.md, CHANGELOG.md and ZENODO_MANIFEST.md must name ${VERSION}, and the" >&2
  echo "      manifest's version-DOI line must carry ${DOI}, a DOI it names nowhere else." >&2
  exit 1; }
OPEN="$(git grep -n -E '\[(RELEASE DATE|VERSION DOI|ARTICLE DOI)\]|RESERVE-ON-ZENODO|RELEASE-DATE' -- '*.md' '*.cff' ':!article_v1.1.0/workflow' || true)"
[ -z "$OPEN" ] || { echo "FAIL: placeholders are still open:" >&2; echo "$OPEN" | cut -c1-140 >&2; exit 1; }
# One folder per release, so packaging one release cannot overwrite another's deposited archive.
OUT="${HOME}/lactotypedb_zenodo_deposit_${VERSION}"
# The date of the release's source data, so two people who pack one release get the same bytes.
MTIME="$(python3 -c 'import sys; sys.path.insert(0, "src"); import version; print(version.RELEASES[version.VERSION])') 00:00:00Z"

EXTRA=(
  "outputs/classifier/db/unassigner_species.fasta"
  "outputs/classifier/canonical_species.tsv"
)

for f in "${EXTRA[@]}"; do
  [[ -f "$f" ]] || { echo "FAIL: $f is missing; the manifest says the deposit carries it" >&2; exit 1; }
done

LIST="$(mktemp)"
trap 'rm -f "$LIST"; [[ -z "${TAR:-}" ]] || rm -f "$TAR.part"' EXIT
{ git ls-files; printf '%s\n' "${EXTRA[@]}"; } | sort -u > "$LIST"

# No genome and no unpacked PGAP file may reach the source archive.
if grep -qE '^(data/genomes/|data/pgap/)' "$LIST"; then
  echo "FAIL: genome or PGAP payload in the source inclusion set" >&2; exit 1
fi

N=$(wc -l < "$LIST")
echo "inclusion set: ${N} files ($(git ls-files | wc -l) tracked + ${#EXTRA[@]} named)"

mkdir -p "$OUT"
TAR="${OUT}/lactotypedb-${VERSION}-source.tar.gz"
[[ ! -e "$TAR" ]] || {
  echo "FAIL: ${TAR} exists. Move it aside before packaging this release again." >&2; exit 1; }

# --sort=name pins member order; --mtime and --owner/--group pin the metadata;
# gzip -n keeps the build time out of the gzip header.
# --mode records each member as 644, or as 755 where the file is executable. Without it tar records
# the permission bits of the working tree, which follow the file-creation mask of the checkout (664
# under umask 002, 644 under umask 022) and any read-only flag set on a file.
tar --create \
    --files-from="$LIST" \
    --transform="s,^,${PREFIX}/," \
    --sort=name \
    --mtime="$MTIME" \
    --owner=0 --group=0 --numeric-owner \
    --mode='u+rw,go+rX,go-w' \
    --format=gnu \
    --file=- \
| gzip -9 -n > "$TAR.part"
# Renamed only once tar and gzip have both succeeded, so a failed run leaves no file under the
# archive's name, and the exit trap removes the partial file.
mv "$TAR.part" "$TAR"

echo "wrote ${TAR}"
echo "members: $(tar tzf "$TAR" | grep -vc '/$')"
echo "sha256:  $(sha256sum "$TAR" | cut -d' ' -f1)"
