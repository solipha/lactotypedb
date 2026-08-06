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
