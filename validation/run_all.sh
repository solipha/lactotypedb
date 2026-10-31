#!/usr/bin/env bash
# Run every standalone build-only guard, plus the shipped FAIL-demonstrations. Each guard
# passes on real/valid data and fails on the exact defect it guards against; a non-zero exit
# from any of them is a real regression. See validation/README.md.
set -euo pipefail
export PYTHONHASHSEED=0 LC_ALL=C LANG=C
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"

# Resolve the current LPSN snapshot for guard_rhamnosus; fall back to the newest on disk if
# CURRENT.json has not been written yet (e.g. running the guards before the first acquire).
LPSN_ARG=""
if [[ ! -f data/inputs/frozen/CURRENT.json ]]; then
  LPSN_ARG="$(ls -1d data/inputs/frozen/*/lpsn/lpsn_raw.json 2>/dev/null | sort | tail -1 || true)"
fi

echo "=================== standalone guards (validation/) ==================="
python3 validation/guard_fromtype.py
echo
python3 validation/guard_mimag.py
echo
python3 validation/guard_tier3.py
echo
python3 validation/guard_tier4.py
echo
python3 validation/guard_snapshot.py
echo
python3 validation/guard_rhamnosus.py $LPSN_ARG
echo
python3 validation/guard_ribotyper.py
echo
# Both forms run: the real deposit passes, and the checks are shown able to fire. The
# normal run alone would satisfy a manifest that agrees with itself about nothing.
python3 validation/guard_manifest.py
python3 validation/guard_manifest.py --self-test
echo
python3 validation/guard_reproduce.py --self-test
echo
python3 validation/guard_conspecific_benchmark.py
echo
# guard_unassigner_patch_inert.py is deliberately not run here. It imports and executes the
# amplicon classifier's tools, which live in the ltdb_classifier environment rather than this one,
# and it needs a checkout of the pinned unassigner commit. Run it there:
#   conda activate ltdb_classifier
#   python validation/guard_unassigner_patch_inert.py
echo "note: guard_unassigner_patch_inert.py runs under ltdb_classifier; see validation/README.md"
echo
echo "=================== shipped harnesses (src/) ========================="
# Each harness's exit status is read directly. Under set -e, `cmd && echo` does not stop the script
# when cmd fails, and the run would end with the line below.
python3 src/test_lib.py >/dev/null || { echo "FAIL: src/test_lib.py" >&2; exit 1; }
echo "src/test_lib.py: OK (primitives FAIL+PASS)"
python3 src/checks.py --fail >/dev/null || { echo "FAIL: src/checks.py --fail" >&2; exit 1; }
echo "src/checks.py --fail: OK (every registered check fires FAIL)"
echo
echo "all guards passed: correct on real data, and each proven able to go to FAIL."
