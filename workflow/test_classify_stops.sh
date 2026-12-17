#!/usr/bin/env bash
# The stops of classify_amplicons.sh, and what a run leaves behind. R and the environment of Unassigner are stand-ins here,
# so the runs end at step 2 and this suite needs neither. test_read_input.py tests the checks of the user's files.
# Run by bash src/run.sh test.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CA="$HERE/classify_amplicons.sh"
T="$(mktemp -d)" || exit 1
trap 'rm -rf "${T:?}"' EXIT
fails=0
pass() { echo "  PASS  $1"; }
fail() { echo "  FAIL  $1"; fails=$((fails + 1)); }

# The stand-in for R reports the versions asked for, and writes a step 1 table that places no sequence in the family.
mkdir -p "$T/conda/envs/standin/bin"
ln -s "$(command -v python3)" "$T/conda/envs/standin/bin/python"
cat > "$T/Rscript" <<'R'
#!/usr/bin/env bash
[ "$1" != -e ] || { echo "dada2 1.38.0 R 4.5.3"; exit 0; }
tag=stage1
while [ $# -gt 0 ]; do
  case "$1" in --input) in=$2; shift ;; --outdir) out=$2; shift ;; --chunk) tag="stage1_chunk$2"; shift ;; esac
  shift
done
{ printf 'feature\tverdict\n'; sed -n 's/^>\(.*\)/\1\tout_of_family/p' "$in"; } > "$out/$tag.tsv"
echo standin > "$out/$tag.provenance.tsv"
R
chmod +x "$T/Rscript"; echo x > "$T/silva.gz"
export MAMBA_ROOT_PREFIX="$T/conda" LTDB_CLASSIFIER_ENVS=standin
opts=(--region V3-V4 --rscript "$T/Rscript" --silva-trainset "$T/silva.gz" --launch-stagger 0 --min-free-gb 0)
QUERIES="$HERE/example/queries.fasta"; N="$(grep -c '^>' "$QUERIES")"

# check <label> <exit code> <part of the message> <arguments...>: the run stops so, and leaves no output folder.
n=0
check() {
  local label=$1 want=$2 msg=$3 out rc
  shift 3
  n=$((n + 1))
  out="$(bash "$CA" "$@" --outdir "$T/out$n" 2>&1)"
  rc=$?
  if [ "$rc" -eq "$want" ] && [[ "$out" == *"$msg"* ]] && [ ! -e "$T/out$n" ]; then pass "$label (exit $rc)"
  else fail "$label: exit $rc where $want is expected; output: ${out:0:300}"; fi
}
: > "$T/empty.fasta"; printf '>q1\nACGTACGT\n>q2 x\nACGNNACGT\n' > "$T/n.fasta"
check "--chimera-calls is refused" 2 "set by this script from --seqtab" --input "$QUERIES" "${opts[@]}" --chimera-calls "$T/x.tsv"
check "--featregion=PATH is refused" 2 "written by this script from --region" --input "$QUERIES" "${opts[@]}" --featregion="$T/x.tsv"
check "a run without --region stops" 1 "usage: bash classify_amplicons.sh" --input "$QUERIES"
check "an unknown region stops" 1 "--region V34 is not one of:" --input "$QUERIES" --region V34
check "an empty query set stops" 1 "no such query set, or it is empty" --input "$T/empty.fasta" "${opts[@]}"
check "a missing R stops before anything runs" 1 "no Rscript" --input "$QUERIES" "${opts[@]}" --rscript "$T/no_such_R"
check "a missing SILVA file stops before anything runs" 1 "the SILVA training set is not at" --input "$QUERIES" "${opts[@]}" --silva-trainset "$T/none.gz"
check "a sequence with an N stops" 1 "other letters than A, C, G and T: 1 (q2)" --input "$T/n.fasta" "${opts[@]}"

# An update that did not reach its end leaves no release name, and the workflow then has no release to read.
# shellcheck disable=SC1091
source "$HERE/pipeline/repo_root.sh"
mkdir -p "$T/repo/outputs/classifier" "$T/repo/outputs/2027-01-01"; echo ">x" > "$T/repo/outputs/2027-01-01/lactotypedb.fasta"
ltdb_release_dir "$T/repo" > /dev/null 2>&1 && fail "references without a release name are used"
echo 2027-01-01 > "$T/repo/outputs/classifier/release.txt"
if [ "$(ltdb_release_dir "$T/repo")" = "$T/repo/outputs/2027-01-01" ]; then pass "the workflow reads the release its references were built from"
else fail "the release of the references is not found"; fi

# The user's own files in the output folder, under the names the run uses, keep their bytes.
mkdir -p "$T/own"; sed 's/$/\r/' "$QUERIES" > "$T/own/queries.fasta"; before="$(cksum < "$T/own/queries.fasta")"
bash "$CA" --input "$T/own/queries.fasta" "${opts[@]}" --outdir "$T/own" > /dev/null 2>&1
if [ "$(cksum < "$T/own/queries.fasta")" = "$before" ] && [ -s "$T/own/run/queries.fasta" ]; then pass "the user's files in the output folder are not changed"
else fail "the user's files in the output folder are changed"; fi

# A folder with results of an earlier run: a mistyped path leaves them, and a run that begins and then stops does not.
mkdir -p "$T/used/rank_calls" "$T/used/chimera"; echo old | tee "$T/used/rank_calls/x.tsv" > "$T/used/chimera/x.tsv"
bash "$CA" --input "$QUERIES" "${opts[@]}" --seqtab "$T/no_such.tsv" --outdir "$T/used" > /dev/null 2>&1
if [ -e "$T/used/rank_calls/x.tsv" ] && [ -e "$T/used/chimera/x.tsv" ]; then pass "a mistyped --seqtab leaves a finished result"
else fail "a mistyped --seqtab removes a finished result"; fi
bash "$CA" --input "$QUERIES" "${opts[@]}" --outdir "$T/used" > /dev/null 2>&1
if [ ! -e "$T/used/rank_calls" ] && [ ! -e "$T/used/chimera" ]; then pass "a run that stops leaves no result of an earlier run"
else fail "a run that stops leaves the result of an earlier run"; fi

# One run per folder.
mkdir -p "$T/busy"
out="$(flock "$T/busy/.lock" bash "$CA" --input "$QUERIES" "${opts[@]}" --outdir "$T/busy" 2>&1)"
if [[ "$out" == *"another run is writing to"* ]] && [ ! -e "$T/busy/run" ]; then pass "a second run in the folder of a running one stops"
else fail "a second run in the folder of a running one goes on: ${out:0:300}"; fi

# Other numbers of chunks in one folder, and more chunks than sequences: step 1 covers every sequence once.
for c in 4 3 50; do
  bash "$CA" --input "$QUERIES" "${opts[@]}" --chunks "$c" --outdir "$T/chunks" > "$T/chunks.log" 2>&1
  if [ "$(tail -n +2 "$T/chunks/run/stage1_all.tsv" | cut -f1 | sort -u | wc -l)" -eq "$N" ] \
     && [ "$(wc -l < "$T/chunks/run/stage1_all.tsv")" -eq $((N + 1)) ] && ! grep -q "expected" "$T/chunks.log"; then pass "--chunks $c after another number"
  else fail "--chunks $c after another number: $(tail -n 2 "$T/chunks.log" | cut -c1-200)"; fi
done

[ "$fails" -eq 0 ] || { echo "test_classify_stops: $fails case(s) failed" >&2; exit 1; }
echo "test_classify_stops: every stop fires, and no run leaves what it should not"
