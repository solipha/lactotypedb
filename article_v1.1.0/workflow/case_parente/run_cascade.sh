#!/usr/bin/env bash
# PATH pinned: vsearch is invoked by bare name.
set -euo pipefail

# Paths are derived from this script's own location, so a clone runs without editing. The
# interpreter root sits outside the repository and is named by environment variable, with the
# default this study used.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/../pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$HERE")" || exit 1
CLS="${LTDB_CLASSIFIER_OUT:-$REPO/outputs/classifier}"
ENVBIN="${LTDB_ENV_BIN:-$(ltdb_env_bin ltdb_classifier || true)}"
[ -x "$ENVBIN/python" ] || { echo "FATAL: no ltdb_classifier environment under $(ltdb_conda_roots | tr '\n' ' ')." >&2
                             echo "       Set LTDB_ENV_BIN to the workflow environment's bin directory." >&2; exit 1; }
RELEASE="$(ltdb_release_dir "$REPO")" || exit 1

ENV_BIN=$ENVBIN
C=$HERE
export PATH="$ENV_BIN:$PATH"
QF="${1:?empty-set fasta}"; OD="${2:?out dir}"
"$ENV_BIN/python" "$C/cascade.py" "$QF" \
  $CLS/db/unassigner_species.fasta \
  "$C/data/rrn_copies.fasta" \
  $CLS/validation/family_conspecifics.fasta \
  "$OD" \
  --fallback_fasta "$RELEASE/regions/fallback_pool.fasta"
