#!/usr/bin/env bash
# A bounded-concurrency job pool for false-novelty cells, governed by free memory.
#
#   fn_pool.sh <concurrency> <min_free_gb> <ncpu_per_cell> <ref:region> [<ref:region> ...]
#
# A new cell is launched when a concurrency slot is free and free memory is at or above
# min_free_gb. The concurrency argument sets the ceiling on running cells, and the memory test
# decides when the next one starts. A cell that turns out larger than expected therefore holds the
# pool below its concurrency cap instead of driving the machine into swap, which has caused an
# out-of-memory crash on this host.
set -u
CONC="$1"; MINGB="$2"; NCPU="$3"; shift 3
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
CELL="$HERE/fn_cell.sh"
LOG="${LTDB_MATRIX_FN_OUT:-$REPO/outputs/classifier/matrix_fn}/pool.log"
mkdir -p "$(dirname "$LOG")"
say(){ echo "[$(date -u +%H:%M:%S)] $*" | tee -a "$LOG"; }

pids=()
live_count(){ local n=0 p; for p in "${pids[@]:-}"; do [ -n "${p:-}" ] && kill -0 "$p" 2>/dev/null && n=$((n+1)); done; echo "$n"; }

say "POOL_START conc=$CONC min_free=${MINGB}GB ncpu=$NCPU cells=$#"
for pair in "$@"; do
  ref="${pair%%:*}"; region="${pair##*:}"
  while :; do
    live=$(live_count)
    freeg=$(free -g | awk '/^Mem:/{print $7}')
    { [ "$live" -lt "$CONC" ] && [ "$freeg" -ge "$MINGB" ]; } && break
    sleep 8
  done
  say "launch $ref $region (live=$live free=${freeg}GB)"
  bash "$CELL" "$ref" "$region" "$NCPU" >> "$LOG" 2>&1 & pids+=($!)
done
wait
say "POOL_DONE ($# cells)"
