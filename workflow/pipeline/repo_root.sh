#!/usr/bin/env bash
# ltdb_repo_root -- find the repository root from a script's own location.
#
#   source "$(dirname "${BASH_SOURCE[0]}")/repo_root.sh"
#   REPO="$(ltdb_repo_root "$SOME_DIR_INSIDE_THE_REPO")"
#
# Every reference the workflow reads is resolved from this function rather than from a literal
# "$HOME/lactotypedb/...". A home-directory literal is one machine's layout written into shipping
# code, and a clone anywhere else resolves each reference to a path that does not exist: the
# step-2 reference, the step-2 classifier itself, and the step-3 type-strain set. None of those
# failures names the missing root, and one reports the query set instead.
#
# The root is found by marker file rather than by counting parents. These scripts are read from two
# locations at different depths (the working tree and the deposited copy), so a fixed number of
# ".." is right in one and silently wrong in the other.

# ltdb_conda_roots -- the folders whose envs/ subfolder holds the workflow's conda environments, one
# per line, in this order: ~/miniforge3, ~/miniconda3, the installation of the conda the shell runs
# ($CONDA_EXE, set by conda's shell hook), a micromamba root ($MAMBA_ROOT_PREFIX), and ~/.conda,
# where conda writes environments when its installation is not writable. A caller tries each
# environment name in turn against every folder in this order and takes the first environment
# found, so with one name the two home installations come first. With HOME unset the three home
# folders are left out, so no root-level /miniforge3 or /.conda is searched.
ltdb_conda_roots () {
  if [ -n "${HOME:-}" ]; then printf '%s\n' "$HOME/miniforge3" "$HOME/miniconda3"; fi
  if [ -n "${CONDA_EXE:-}" ]; then printf '%s\n' "$(dirname "$(dirname "$CONDA_EXE")")"; fi
  if [ -n "${MAMBA_ROOT_PREFIX:-}" ]; then printf '%s\n' "$MAMBA_ROOT_PREFIX"; fi
  if [ -n "${HOME:-}" ]; then printf '%s\n' "$HOME/.conda"; fi
}

# ltdb_env_bin <name>... -- the bin folder of the first environment found, trying each name in turn
# against every folder ltdb_conda_roots lists. Prints nothing and returns 1 where none exists.
ltdb_env_bin () {
  local e root
  for e in "$@"; do
    while IFS= read -r root; do
      if [ -d "$root/envs/$e/bin" ]; then printf '%s\n' "$root/envs/$e/bin"; return 0; fi
    done < <(ltdb_conda_roots)
  done
  return 1
}

# ltdb_check_vsearch <vsearch binary> -- print the first line `<binary> --version` writes, and return
# 0 only where it names exactly the vsearch version src/version.py pins. The output is captured whole
# before it is read, because a pipe into head or grep closes early and vsearch then dies on SIGPIPE.
# workflow/paths.py applies the same rule to the Python steps (check_vsearch).
ltdb_check_vsearch () {
  local raw line pin got here
  here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  pin="$(python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import version; print(version.VSEARCH_VERSION)' \
         "$(ltdb_repo_root "$here")/src")" || return 1
  raw="$("$1" --version 2>&1 || true)"
  line="${raw%%$'\n'*}"
  got="$(printf '%s\n' "$line" | sed -n 's/^vsearch v\([0-9][0-9.]*[0-9]\).*/\1/p')"
  if [ "$got" != "$pin" ]; then
    echo "FATAL: vsearch $pin is required (src/version.py), found: ${line:-no version line}" >&2
    return 1
  fi
  printf '%s\n' "$line"
}

# ltdb_release_dir <repository root> -- the database release folder, outputs/<version>, with the
# version read from src/version.py, its one definition.
ltdb_release_dir () {
  local v
  v="$(python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import version; print(version.OUTPUT_ROOT)' "$1/src")" || return 1
  printf '%s\n' "$1/$v"
}

ltdb_repo_root () {
  local d="${1:-$PWD}"
  d="$(cd "$d" && pwd)"
  while [ ! -f "$d/src/version.py" ]; do
    local parent
    parent="$(dirname "$d")"
    if [ "$parent" = "$d" ]; then
      echo "FATAL: cannot find the repository root above ${1:-$PWD}" >&2
      echo "       Expected an ancestor holding src/version.py." >&2
      return 1
    fi
    d="$parent"
  done
  printf '%s\n' "$d"
}
