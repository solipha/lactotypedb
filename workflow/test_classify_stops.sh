#!/usr/bin/env bash
# The stops of classify_amplicons.sh that the documentation describes, each run on the argument that
# triggers it. Every case must exit with its stated code, print its stated message, and leave no
# output folder behind. Run by bash src/run.sh test.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CA="${CLASSIFY_AMPLICONS:-$HERE/classify_amplicons.sh}"
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
printf '>q1\nACGTACGTACGT\n' > "$T/q.fasta"
: > "$T/empty.fasta"
fails=0

# check <label> <expected exit code> <expected message fragment> <arguments...>
# Each case writes to its own output folder, $T/out<n>, which must not exist afterwards.
n=0
check() {
  local label=$1 want=$2 msg=$3 out rc
  shift 3
  n=$((n + 1))
  out="$(bash "$CA" "$@" --outdir "$T/out$n" 2>&1)"
  rc=$?
  if [ "$rc" -eq "$want" ] && [[ "$out" == *"$msg"* ]] && [ ! -e "$T/out$n" ]; then
    echo "  PASS  $label (exit $rc)"
  else
    echo "  FAIL  $label: exit $rc where $want is expected; output: ${out:0:200}"
    fails=$((fails + 1))
  fi
}

base=(--input "$T/q.fasta" --region V3-V4)
check "--chimera-calls is refused" 2 "set by this script from --seqtab" "${base[@]}" --chimera-calls "$T/x.tsv"
check "--chimera-calls=PATH is refused" 2 "set by this script from --seqtab" "${base[@]}" --chimera-calls="$T/x.tsv"
check "--featregion is refused" 2 "written by this script from --region" "${base[@]}" --featregion "$T/x.tsv"
check "--featregion=PATH is refused" 2 "written by this script from --region" "${base[@]}" --featregion="$T/x.tsv"
check "a run without --region stops" 1 "usage: bash classify_amplicons.sh" --input "$T/q.fasta"
check "an empty query set stops" 1 "no such query set, or it is empty" --input "$T/empty.fasta" --region V3-V4

[ "$fails" -eq 0 ] || { echo "test_classify_stops: $fails case(s) failed" >&2; exit 1; }
echo "test_classify_stops: every documented stop fires, and none leaves an output folder"
