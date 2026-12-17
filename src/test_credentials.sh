#!/usr/bin/env bash
# A live fetch stops, before it sends a request, where a credential is unset or still holds the
# placeholder of .env.example. Run by bash src/run.sh test.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T="$(mktemp -d)" || exit 1
trap 'rm -rf "$T"' EXIT
fails=0
# check <label> <expected message> <run.sh arguments...>. HOME is a folder of the test, and a python3
# that reports itself stands first on PATH, so a run that goes on past the check is seen.
printf '#!/bin/sh\necho REACHED_THE_FETCH; exit 1\n' > "$T/python3"; chmod +x "$T/python3"
check() {
  local label=$1 msg=$2 out; shift 2
  out="$(env -i HOME="$T" PATH="$T:/usr/bin:/bin" bash "$ROOT/src/run.sh" "$@" 2>&1)"
  if [[ "$out" == *"$msg"* && "$out" != *REACHED_THE_FETCH* ]]; then echo "  PASS  $label"
  else echo "  FAIL  $label; output: ${out:0:200}"; fails=$((fails + 1)); fi
}
check "pipeline stops on an unset credential" "NCBI_API_KEY is not set" pipeline
check "acquire stops on an unset credential" "LPSN_USER is not set" acquire lpsn
cp "$ROOT/.env.example" "$T/.lactotypedb.env"
check "pipeline stops on the placeholders of .env.example" "still holds a placeholder" pipeline
check "acquire stops on the placeholders of .env.example" "still holds a placeholder" acquire all
check "pipeline stops on a mode that does not exist" "takes 'frozen [DATE]' or nothing" pipeline frozn
[ "$fails" -eq 0 ] || { echo "test_credentials: $fails case(s) failed" >&2; exit 1; }
