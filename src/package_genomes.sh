#!/usr/bin/env bash
# Write the release's genome archive: every genome file tables/staging.csv lists, each checked
# against the sha256 recorded there, as genomes/<file> in a tar sorted by name, with owner and group
# 0, fixed permission bits (--mode: 644, or 755 where the file is executable), a fixed modification
# time and gzip -n, so two runs over the same files write the same bytes.
# Extracting it with `tar xzf <archive> -C data` writes data/genomes/, which the staging step reads.
#
#   bash src/package_genomes.sh    # writes ~/lactotypedb_zenodo_deposit_<version>/lactotypedb-<version>-genomes.tar.gz
set -euo pipefail
cd "$(dirname "$0")/.."

VERSION="$(sed -n 's/^version: *//p' CITATION.cff)"
[[ "$VERSION" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || {
  echo "FAIL: CITATION.cff carries no version of the form vX.Y.Z (read '${VERSION}')" >&2; exit 1; }
OUTROOT="$(python3 -c 'import sys; sys.path.insert(0, "src"); import version; print(version.OUTPUT_ROOT)')"
STAGING="$OUTROOT/tables/staging.csv"
[[ -s "$STAGING" ]] || { echo "FAIL: $STAGING is missing; build the release first" >&2; exit 1; }
OUT="${HOME}/lactotypedb_zenodo_deposit_${VERSION}"
TAR="${OUT}/lactotypedb-${VERSION}-genomes.tar.gz"
[[ ! -e "$TAR" ]] || { echo "FAIL: ${TAR} exists. Move it aside before packaging again." >&2; exit 1; }

LIST="$(mktemp)"
trap 'rm -f "$LIST" "$TAR.part"' EXIT
python3 - "$STAGING" "$LIST" <<'PY'
import csv, hashlib, sys
rows = [r for r in csv.DictReader(open(sys.argv[1], newline="")) if r["kind"] == "genome"]
with open(sys.argv[2], "w") as out:
    for r in sorted(rows, key=lambda r: r["path"]):
        path = r["path"]
        if not path.startswith("data/genomes/"):
            sys.exit(f"FAIL: staging.csv names {path}, outside data/genomes/")
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        if h.hexdigest() != r["sha256"]:
            sys.exit(f"FAIL: {path} has sha256 {h.hexdigest()[:16]}, staging.csv records {r['sha256'][:16]}")
        out.write(path[len("data/"):] + "\n")
print(f"{len(rows)} genome files checked against {sys.argv[1]}")
PY

mkdir -p "$OUT"
tar --create -C data \
    --files-from="$LIST" \
    --sort=name \
    --mtime="2020-01-01 00:00:00Z" \
    --owner=0 --group=0 --numeric-owner \
    --mode='u+rw,go+rX,go-w' \
    --format=gnu \
    --file=- \
| gzip -9 -n > "$TAR.part"
mv "$TAR.part" "$TAR"
echo "wrote ${TAR}"
echo "members: $(tar tzf "$TAR" | grep -vc '/$')"
echo "sha256:  $(sha256sum "$TAR" | cut -d' ' -f1)"
