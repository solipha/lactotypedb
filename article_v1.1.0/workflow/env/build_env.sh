#!/usr/bin/env bash
# Reproducible build of the LactoTypeDB amplicon-workflow environment.
# One conda env + two pinned Bittinger tools (patched) + parasail. workflow/README.md says what
# each pin is for and why the superseded patches beside them must not be applied.
#
#     bash workflow/env/build_env.sh
#     bash workflow/env/build_env.sh --selftest    # prove the byte check can go to FAIL
#
# ENV_NAME and TOOLS_DIR are overridable, so this script can be exercised on a machine that
# already carries an install. Both default to what a first-time user gets.
#
# Three hazards this script is built to avoid:
#   1. Applying workflow/patches/*_lactotypedb.patch. Both are superseded. Both apply with rc=0
#      and neither reproduces the tool the published results were computed with: the unassigner
#      one leaves mismatch_db.py wrong, and the stackebrandtcurves one leaves all three of
#      application.py, refseq.py and search.py wrong. The authoritative pair is *_installed.patch,
#      round-trip proven against a pristine checkout. The superseded pair is kept as this
#      script's known-FAIL fixtures under --selftest.
#   2. Reporting success on a swallowed exit code. `conda env create ... || echo "env exists"`
#      reports a failed solve as a benign skip, and `git apply ... || echo "already applied?"`
#      installs an unpatched tool with nothing to signal it.
#   3. Trusting a clean `git apply` exit. It reports internal consistency rather than
#      correctness. Every patched file is checked against tool_bytes.tsv, which is the one
#      definition of those values.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PATCHES="$HERE/../patches"
MANIFEST="$HERE/tool_bytes.tsv"
TOOLS="${TOOLS_DIR:-$HOME/tools}"
ENV_NAME="${ENV_NAME:-ltdb_classifier}"

# The conda installation is found, not assumed. A hardcoded ~/miniconda3 fails on miniforge,
# mambaforge, or any system-wide install, and fails at `source` with no useful message.
if [ -n "${CONDA_EXE:-}" ] && [ -x "${CONDA_EXE}" ]; then
  CONDA_BASE="$("${CONDA_EXE}" info --base)"
elif command -v conda >/dev/null 2>&1; then
  CONDA_BASE="$(conda info --base)"
else
  echo "FATAL: conda is not on PATH and CONDA_EXE is not set. Install conda or mamba first." >&2
  exit 1
fi
[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || {
  echo "FATAL: no conda.sh under $CONDA_BASE/etc/profile.d/" >&2; exit 1; }
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"

# ---------------------------------------------------------------- the byte check
#
# Reads tool_bytes.tsv and compares every recorded file. A `patched` row that still holds its
# pristine bytes means the patch did not take; a `control` row that moved means the checkout
# moved, not the patch, which is a different diagnosis. Returns non-zero on any mismatch.
verify_bytes () {                      # verify_bytes <tool> <checkout-dir>
  local tool="$1" dir="$2" rc=0 t c path want state got
  local seen=0
  while IFS=$'\t' read -r t c path want state; do
    case "$t" in ''|'#'*) continue ;; esac
    [ "$t" = "$tool" ] || continue
    seen=$((seen + 1))
    if [ ! -f "$dir/$path" ]; then
      echo "  MISSING  $path" >&2; rc=1; continue
    fi
    got="$(sha256sum "$dir/$path" | cut -d' ' -f1)"
    if [ "$got" = "$want" ]; then
      printf '  ok       %-42s %s\n' "$path" "$state"
    else
      printf '  MISMATCH %-42s %s\n           got %s\n           want %s\n' \
             "$path" "$state" "$got" "$want" >&2
      rc=1
    fi
  done < "$MANIFEST"
  # A manifest that names no row for this tool would pass vacuously.
  [ "$seen" -gt 0 ] || { echo "  FATAL: $MANIFEST holds no rows for $tool" >&2; return 1; }
  return $rc
}

# ---------------------------------------------------------------- patch application
#
# Three outcomes, three exits. Applies cleanly; already applied (the reverse applies), which is
# fine on a re-run; or neither, which is fatal. A single `|| echo` fallback collapses the third
# into the second.
# Clone if absent, then put the tree on the pinned commit. The plain-directory case is checked
# before the checkout, because a TOOLS_DIR entry can be a plain directory copy with no .git, which
# carries no base commit and cannot say what it was derived from. Without this
# check the run still refuses, but with git's "not a git repository" and exit 128, which names
# neither the directory's real problem nor what to do about it.
ensure_checkout () {                   # ensure_checkout <dir> <url> <commit>
  local dir="$1" url="$2" commit="$3"
  [ -d "$dir" ] || git clone -q "$url" "$dir"
  [ -d "$dir/.git" ] || {
    echo "FATAL: $dir exists but is not a git checkout, so its base commit is unknown and the" >&2
    echo "       patch state cannot be established. Move it aside and re-run to clone afresh," >&2
    echo "       or point TOOLS_DIR elsewhere." >&2
    return 1; }
  git -C "$dir" checkout -q "$commit"
}

apply_patch () {                       # apply_patch <checkout-dir> <patch>
  local dir="$1" patch="$2"
  [ -f "$patch" ] || { echo "FATAL: no such patch: $patch" >&2; return 1; }
  if git -C "$dir" apply --check "$patch" 2>/dev/null; then
    git -C "$dir" apply "$patch"
    echo "  applied  $(basename "$patch")"
  elif git -C "$dir" apply --reverse --check "$patch" 2>/dev/null; then
    echo "  already applied, left alone: $(basename "$patch")"
  else
    echo "FATAL: $(basename "$patch") neither applies nor is already applied in $dir." >&2
    echo "       The checkout is not the pinned commit, or the tree carries other edits." >&2
    git -C "$dir" apply --check "$patch" >&2 || true
    return 1
  fi
}

pinned_commit () {                     # pinned_commit <tool>  -> the commit tool_bytes.tsv pins
  awk -F'\t' -v t="$1" '$1==t {print $2; exit}' "$MANIFEST"
}

# ---------------------------------------------------------------- selftest
#
# The known-FAIL half. Runs the byte check against a tree built with the superseded patch and
# requires it to go to FAIL, then against the authoritative patch and requires PASS. Both
# fixtures are real git checkouts at the pinned commit, which is the shape the installer passes
# Without this, a PASS from verify_bytes is unproven.
if [ "${1:-}" = "--selftest" ]; then
  WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
  fails=0
  run_case () {                        # run_case <tool> <upstream> <commit> <patch> <expect>
    local tool="$1" url="$2" commit="$3" patch="$4" expect="$5"
    local src="$WORK/src_$tool" tree="$WORK/${tool}_$(basename "$patch" .patch)"
    if [ ! -d "$src" ]; then
      if [ -d "$TOOLS/$tool/.git" ]; then git clone -q --no-local "$TOOLS/$tool" "$src"
      else git clone -q "$url" "$src"; fi
      git -C "$src" checkout -q "$commit"
    fi
    mkdir -p "$tree"
    git -C "$src" archive HEAD | tar -x -C "$tree"
    git -C "$tree" init -q 2>/dev/null || true
    echo "--- $tool  $(basename "$patch")  expect=$expect"
    git -C "$tree" apply "$patch" 2>&1 | sed 's/^/    /' || true
    if verify_bytes "$tool" "$tree" >/dev/null 2>&1; then got=PASS; else got=FAIL; fi
    if [ "$got" = "$expect" ]; then echo "    $got as expected"
    else echo "    GOT $got, EXPECTED $expect" >&2; fails=$((fails + 1)); fi
  }
  UNA_C="$(pinned_commit unassigner)"; STK_C="$(pinned_commit stackebrandtcurves)"
  run_case unassigner https://github.com/PennChopMicrobiomeProgram/unassigner "$UNA_C" \
           "$PATCHES/unassigner_1.1.1_installed.patch" PASS
  run_case unassigner https://github.com/PennChopMicrobiomeProgram/unassigner "$UNA_C" \
           "$PATCHES/unassigner_lactotypedb.patch" FAIL
  run_case stackebrandtcurves https://github.com/kylebittinger/stackebrandtcurves "$STK_C" \
           "$PATCHES/stackebrandtcurves_installed.patch" PASS
  run_case stackebrandtcurves https://github.com/kylebittinger/stackebrandtcurves "$STK_C" \
           "$PATCHES/stackebrandtcurves_lactotypedb.patch" FAIL
  [ "$fails" -eq 0 ] && { echo "selftest: 4 of 4 as expected"; exit 0; }
  echo "selftest: $fails case(s) wrong" >&2; exit 1
fi

# ---------------------------------------------------------------- 1. the conda environment
echo "==> conda environment '$ENV_NAME' from $HERE/environment.yml"
if conda env list | awk '{print $1}' | grep -qx -- "$ENV_NAME"; then
  if [ "${LTDB_ENV_REUSE:-0}" = "1" ]; then
    echo "    '$ENV_NAME' exists; LTDB_ENV_REUSE=1, so it is reused as is."
    echo "    Nothing here proves it matches environment.yml."
  else
    echo "FATAL: a conda environment named '$ENV_NAME' already exists." >&2
    echo "       'conda env create' does not rebuild it; on conda 26.x it silently UPDATES it," >&2
    echo "       so the pinned environment.yml would not be what you end up running." >&2
    echo "       Choose one:" >&2
    echo "         conda env remove -n $ENV_NAME     # then re-run this script" >&2
    echo "         ENV_NAME=other bash $0            # build under a different name" >&2
    echo "         LTDB_ENV_REUSE=1 bash $0          # reuse it as is, unverified" >&2
    exit 1
  fi
else
  conda env create -n "$ENV_NAME" -f "$HERE/environment.yml"
fi
conda activate "$ENV_NAME"
echo "    active: $(python -c 'import sys; print(sys.executable)')"

# ---------------------------------------------------------------- 2. parasail
# Also in environment.yml's pip section; named here so a reused env still gets it.
pip install --quiet "parasail==1.3.4"

# ---------------------------------------------------------------- 3. unassigner 1.1.1
# Tanes 2024, patched for the unequal qrow/trow rows vsearch returns on indel-containing pairs
# The patch state is load-bearing for a published claim rather than an implementation
# detail: cite it as "unassigner 1.1.1 (row-validation patched)".
UNA_COMMIT="$(pinned_commit unassigner)"
[ -n "$UNA_COMMIT" ] || { echo "FATAL: no unassigner commit in $MANIFEST" >&2; exit 1; }
echo "==> unassigner @ $UNA_COMMIT -> $TOOLS/unassigner"
mkdir -p "$TOOLS"
ensure_checkout "$TOOLS/unassigner" \
  https://github.com/PennChopMicrobiomeProgram/unassigner "$UNA_COMMIT"
apply_patch "$TOOLS/unassigner" "$PATCHES/unassigner_1.1.1_installed.patch"
verify_bytes unassigner "$TOOLS/unassigner" || {
  echo "FATAL: the unassigner build is not the validated one. Do not use it." >&2; exit 1; }
pip install -e "$TOOLS/unassigner" --no-deps --quiet

# ---------------------------------------------------------------- 4. stackebrandtcurves
# Bittinger, patched: emit vsearch id2, ftp/download robustness. Upstream publishes no tags,
# so the commit is the version.
STK_COMMIT="$(pinned_commit stackebrandtcurves)"
[ -n "$STK_COMMIT" ] || { echo "FATAL: no stackebrandtcurves commit in $MANIFEST" >&2; exit 1; }
echo "==> stackebrandtcurves @ $STK_COMMIT -> $TOOLS/stackebrandtcurves"
ensure_checkout "$TOOLS/stackebrandtcurves" \
  https://github.com/kylebittinger/stackebrandtcurves "$STK_COMMIT"
apply_patch "$TOOLS/stackebrandtcurves" "$PATCHES/stackebrandtcurves_installed.patch"
verify_bytes stackebrandtcurves "$TOOLS/stackebrandtcurves" || {
  echo "FATAL: the stackebrandtcurves build is not the validated one. Do not use it." >&2; exit 1; }
pip install -e "$TOOLS/stackebrandtcurves" --no-deps --quiet

# ---------------------------------------------------------------- 5. verify, do not assert
# The verification commands are run here rather than printed for an operator to run. The import
# path is checked too, because an editable install elsewhere on sys.path silently wins.
echo "==> verifying the installed environment"
unassign --version
trimragged --help  >/dev/null
stackebrandtcurve --help >/dev/null
vsearch --version 2>&1 | head -1
python - "$TOOLS" <<'PY'
import sys, pathlib
tools = pathlib.Path(sys.argv[1]).resolve()
import unassigner, stackebrandtcurves
bad = 0
for mod in (unassigner, stackebrandtcurves):
    p = pathlib.Path(mod.__file__).resolve()
    ok = tools in p.parents
    print(f"  {'ok      ' if ok else 'WRONG   '} {mod.__name__} imports from {p}")
    bad += 0 if ok else 1
if bad:
    sys.exit(f"FATAL: {bad} module(s) import from outside {tools}; another copy is on sys.path.")
PY

echo
echo "Done. Environment '$ENV_NAME' is built and both tools match tool_bytes.tsv."
echo "  conda activate $ENV_NAME"
