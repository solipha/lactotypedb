#!/usr/bin/env bash
# Step 2 of the recommended workflow: species rule-out against LactoTypeDB.
#
# PATH is pinned to the classifier environment rather than inherited. classify.py shells out to
# `unassign`, and unassigner's align.py shells out to `vsearch`, both by bare name. An inherited
# PATH would let whichever copy sits first decide the result, which is a version-drift hazard: two
# environments producing two artefacts from one frozen input, with nothing erroring.
#
# No --threshold is passed. The tool's own hard default (min_id 0.975, constant-mismatch-rate) is
# the method, per Tanes et al. 2024. No --ref_mismatch_positions is passed either, so the run is
# constant-rate and mismatch_db.py is never exercised.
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

echo "=== resolved tools ==="
command -v unassign
command -v vsearch
# Captured into a variable rather than piped through `head`. Under `set -o pipefail` the head
# closes the pipe, vsearch takes SIGPIPE, and the pipeline returns 141, which `set -e` then treats
# as a failure of the version check. Exit 141 is 128 + SIGPIPE and means the
# callee succeeded.
vsearch_version="$(vsearch --version 2>&1)"
echo "${vsearch_version%%$'\n'*}"

# Tool identity by bytes rather than by version string. The expected values are read from
# workflow/env/tool_bytes.tsv, which is the one definition of them, so a copy here cannot drift
# from what build_env.sh installed and stage2_ruleout.sh verifies.
echo "=== tool identity (bytes, not version strings) ==="
"$ENV_BIN/python" - "$HERE/env/tool_bytes.tsv" <<'PY'
import hashlib, pathlib, sys, unassigner, unassigner.align
print("unassigner module:", unassigner.__file__)
print("align module     :", unassigner.align.__file__)
expect = {}
for line in open(sys.argv[1], encoding="utf-8"):
    if line.startswith("#") or not line.strip():
        continue
    tool, _commit, path, want, _state = line.rstrip("\n").split("\t")
    if tool == "unassigner":
        expect[pathlib.PurePosixPath(path).name] = want
if not expect:
    raise SystemExit(f"FATAL: {sys.argv[1]} names no unassigner rows, so this check would compare "
                     f"nothing and report a pass having verified nothing")
root = pathlib.Path(unassigner.__file__).parent
bad = []
for name, want in sorted(expect.items()):
    got = hashlib.sha256((root / name).read_bytes()).hexdigest()
    print(f"{name:16s} {'MATCH' if got == want else 'MISMATCH'} {got}")
    if got != want:
        bad.append(name)
if bad:
    raise SystemExit(f"FATAL: unassigner build is not the recorded one: {bad}")
print(f"build identity CONFIRMED against {len(expect)} recorded files "
      f"(unassigner 1.1.1, row-validation patched)")
PY

echo "=== step 2 ==="
QUERIES="$CASE/outputs/step2_queries.fasta"
[ -s "$QUERIES" ] || { echo "FATAL: the query set is missing or empty: $QUERIES" >&2
                       echo "       The worked example's derived tables are not shipped. Build" >&2
                       echo "       them first (see case_parente/README.md)." >&2; exit 1; }
cd "$HERE"
"$ENV_BIN/python" classify.py \
    "$QUERIES" \
    --output_dir "$CASE/outputs/unassign_run" \
    --summary "$CASE/outputs/step2_compatible_sets.tsv" \
    --jobs 8
echo "=== done ==="
