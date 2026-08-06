#!/usr/bin/env bash
# PATH pinned: vsearch is invoked by bare name.
set -euo pipefail

# Paths are derived from this script's own location, so a clone runs without editing. The
# interpreter root sits outside the repository and is named by environment variable, with the
# default this study used.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
CLS="${LTDB_CLASSIFIER_OUT:-$REPO/outputs/classifier}"
ENVBIN="${LTDB_ENV_BIN:-$HOME/miniconda3/envs/ltdb_classifier/bin}"

ENV_BIN=$ENVBIN
C=$HERE
export PATH="$ENV_BIN:$PATH"
QF="${1:?empty-set fasta}"; OD="${2:?out dir}"
"$ENV_BIN/python" "$C/cascade.py" "$QF" \
  $CLS/db/unassigner_species.fasta \
  "$C/data/rrn_copies.fasta" \
  $CLS/validation/family_conspecifics.fasta \
  "$OD" \
  --fallback_fasta $REPO/outputs/v1.0.0/regions/fallback_pool.fasta
