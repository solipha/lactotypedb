#!/usr/bin/env bash
# Full-family step 2. Same contract as run_step2.sh; paths are arguments so a copy of this script
# cannot drift from the set it claims to classify.
set -euo pipefail

# Paths derive from this script's own location, so a clone runs without editing. The interpreter
# root sits outside the repository and is named by environment variable, with the default this
# study used.
CASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HERE="$(cd "$CASE/.." && pwd)"
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
ENV_BIN="${LTDB_ENV_BIN:-$(ltdb_env_bin ltdb_classifier || true)}"
[ -x "$ENV_BIN/python" ] || { echo "FATAL: no python under $ENV_BIN. Set LTDB_ENV_BIN to the" >&2
                              echo "       workflow environment's bin directory." >&2; exit 1; }
export PATH="$ENV_BIN:$PATH"
QUERIES="$CASE/outputs/family/step2_queries_oriented.fasta"
OUTDIR="$CASE/outputs/family/unassign_run_oriented"
SUMMARY="$CASE/outputs/family/step2_compatible_sets_oriented.tsv"
[ -s "$QUERIES" ] || { echo "FATAL: the query set is missing or empty: $QUERIES" >&2
                       echo "       The worked example's derived tables are not shipped. Build" >&2
                       echo "       them first (see case_parente/README.md)." >&2; exit 1; }
echo "queries: $QUERIES  ($(grep -c '^>' "$QUERIES") sequences)"
# Expected bytes read from workflow/env/tool_bytes.tsv, the one definition of them, so this copy
# cannot drift from what build_env.sh installed.
"$ENV_BIN/python" - "$HERE/env/tool_bytes.tsv" <<'PY'
import hashlib, pathlib, sys, unassigner
expect = {}
for line in open(sys.argv[1], encoding="utf-8"):
    if line.startswith("#") or not line.strip():
        continue
    tool, _commit, path, want, _state = line.rstrip("\n").split("\t")
    if tool == "unassigner":
        expect[pathlib.PurePosixPath(path).name] = want
if not expect:
    raise SystemExit(f"FATAL: {sys.argv[1]} names no unassigner rows, so this check would verify "
                     f"nothing and still report a pass")
root = pathlib.Path(unassigner.__file__).parent
bad = [n for n, w in sorted(expect.items())
       if hashlib.sha256((root / n).read_bytes()).hexdigest() != w]
if bad:
    raise SystemExit(f"FATAL: unassigner build changed: {bad}")
print(f"unassigner build identity CONFIRMED against {len(expect)} recorded files")
PY
cd "$HERE"
"$ENV_BIN/python" classify.py "$QUERIES" --output_dir "$OUTDIR" --summary "$SUMMARY" --jobs 20
echo "=== done ==="
