#!/usr/bin/env bash
# Stage 2 -- species-level rule-out within Lactobacillaceae.
#
# Takes the features that stage 1 placed in the family and asks, for each, which of the 460 family type
# strains can be ruled out as its source species. The output is the surviving set rather than a single name:
# at V4 an ambiguous survivor set is the majority outcome, and collapsing it to one species would invent
# a resolution the amplicon does not carry.
#
# The threshold is unassign's own documented hard default (min_id 0.975); --threshold is deliberately
# not passed. The soft default (0.991) demands near-identity and calls true family members novel several
# times more often, which is what produced the earlier inflated novelty count. The mismatch rate is
# constant: the variable-rate model changed no misassignment call on this family, its only faithful
# training pool is outdated, and training it on family conspecifics would be circular.
#
# Usage:
#   stage2_ruleout.sh --stage1 <stage1.tsv> --fasta <features.fasta> --outdir <dir>
#                     [--jobs N] [--reference <460.fasta>] [--env <conda-env>]
set -euo pipefail

BIN="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$BIN/repo_root.sh"
REPO="$(ltdb_repo_root "$BIN")" || exit 1

STAGE1=""; FASTA=""; OUTDIR=""; JOBS=8
# Queries per invocation. unassigner holds its whole query set in memory, measured at ~0.62 MB/query
# plus ~0.11 GB per job process. Total memory therefore scales with the total query count, independently of
# --jobs: splitting into more jobs gives each fewer queries but adds processes. At the production scale
# (~674k in_family features) a single invocation needs ~418 GB, which no machine here has. Batching is
# the only lever that bounds it; --jobs only buys parallelism within a batch.
BATCH=100000
# Resolved from this repository rather than from a literal home directory (see repo_root.sh).
REFERENCE="$REPO/outputs/classifier/db/unassigner_species.fasta"
ENVNAME="ltdb_classifier"
REF_RECORDS_EXPECTED=460

while [ $# -gt 0 ]; do
  case "$1" in
    --stage1)    STAGE1=$2; shift 2 ;;
    --fasta)     FASTA=$2; shift 2 ;;
    --outdir)    OUTDIR=$2; shift 2 ;;
    --jobs)      JOBS=$2; shift 2 ;;
    --batch)     BATCH=$2; shift 2 ;;
    --reference) REFERENCE=$2; shift 2 ;;
    --env)       ENVNAME=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -n "$STAGE1" ] && [ -n "$FASTA" ] && [ -n "$OUTDIR" ] || { echo "--stage1, --fasta and --outdir are required" >&2; exit 2; }
[ -s "$STAGE1" ] || { echo "FATAL: stage1 table missing or empty: $STAGE1" >&2; exit 1; }
[ -s "$FASTA" ]  || { echo "FATAL: feature fasta missing or empty: $FASTA" >&2; exit 1; }

# Resolve the environment without sourcing conda: activation rewrites the shell and hides failures.
# Resolve the environment EXPLICITLY and fail loudly if the named env is absent. The previous form fell
# back to $HOME/miniconda3 whenever the miniforge copy was missing, which on another host silently points
# at another installation that may hold a different build. A wrong-but-present interpreter is worse
# than a missing one: it runs, and the run is unattributable.
ENVBIN=""
mapfile -t CONDA_ROOTS < <(ltdb_conda_roots)
for root in "${CONDA_ROOTS[@]}"; do
  if [ -x "$root/envs/$ENVNAME/bin/python" ]; then ENVBIN="$root/envs/$ENVNAME/bin"; break; fi
done
[ -n "$ENVBIN" ] || {
  echo "FATAL: conda env '$ENVNAME' not found under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       Pass --env with the env name for this machine (default: ltdb_classifier)." >&2
  exit 1; }
echo "  env: $ENVNAME -> $ENVBIN"
[ -x "$ENVBIN/python" ] || { echo "FATAL: no python in env $ENVNAME ($ENVBIN)" >&2; exit 1; }
mkdir -p "$OUTDIR"

## ------------------------------------------------------------------ guards, before spending hours
# unassigner must be the build whose alignment rows are validated; the unpatched build silently emits
# corrupt rows that inflate mismatch counts and therefore manufacture novelty.
# Record the tool's BYTES, not a marker string. A marker in align.py is defeated by a patch that
# gets align.py right and omits mismatch_db.py entirely: it fixes the very defect the marker tests
# for, so the guard passes on the wrong build. Of four hand-maintained patches examined 2026-07-20,
# two reproduce align.py byte-identically while diverging elsewhere -- each internally consistent,
# which is why `patch` accepts all of them and no exit code can tell them apart.
# The marker check is kept as a fast fail; the shas are what identify the build.
"$ENVBIN/python" - "$OUTDIR" <<'PYGUARD'
import hashlib, os, sys, unassigner
d = os.path.dirname(unassigner.__file__)
align = os.path.join(d, "align.py")
if "_rows_are_trustworthy" not in open(align).read():
    sys.exit("FATAL: unassigner is NOT the row-validation-patched build")
rows = []
for f in ("align.py", "mismatch_db.py", "algorithm.py"):
    p = os.path.join(d, f)
    if os.path.exists(p):
        h = hashlib.sha256(open(p, "rb").read()).hexdigest()
        rows.append((f, h))
        print(f"  guard: unassigner/{f} sha256 {h[:16]}")
with open(os.path.join(sys.argv[1], "unassigner_bytes.tsv"), "w") as fh:
    fh.write("file\tsha256\n")
    for f, h in rows:
        fh.write(f"{f}\t{h}\n")
PYGUARD

# Capture then test, with NO pipe anywhere. Piping --version into head or grep closes the pipe after the
# first line, vsearch dies on SIGPIPE, and pipefail turns that into a script abort (exit 141) that reads
# as a missing binary. Take the whole output and slice the first line in the shell instead.
VS_OUT=$(ltdb_check_vsearch "$ENVBIN/vsearch") || exit 1
echo "  guard: $VS_OUT"

# unassigner is a source checkout carrying an uncommitted local fix. vsearch emits aligned rows that
# are untrustworthy on indel-carrying hits, one consumer crashed on it and was patched, and the
# consumers that stayed quiet were left reading the same rows as sound. The patch is in no package
# version, so `unassigner 1.1.1` does not identify the build, and a `git checkout` in that tree
# would change every rule-out call with nothing erroring. It is pinned by content at the point of
# use. The patch itself is workflow/patches/unassigner_1.1.1_installed.patch, against base commit
# 8963713.
#
# The expected bytes are read from workflow/env/tool_bytes.tsv, the one definition of them. They
# were literals here as well as in the installer and in the workflow README, and three copies of a
# value that must agree is how the installer came to build a tool this guard rejects.
UA_DIR=$("$ENVBIN/python" -c 'import unassigner,os;print(os.path.dirname(unassigner.__file__))' 2>/dev/null || true)
[ -n "$UA_DIR" ] || { echo "FATAL: unassigner is not importable in env $ENVNAME" >&2; exit 1; }
UA_MANIFEST="$REPO/workflow/env/tool_bytes.tsv"
[ -s "$UA_MANIFEST" ] || { echo "FATAL: tool byte manifest missing: $UA_MANIFEST" >&2; exit 1; }
ua_checked=0
while IFS=$'\t' read -r ua_tool ua_commit ua_path ua_want ua_state; do
  case "$ua_tool" in ''|'#'*) continue ;; esac
  [ "$ua_tool" = "unassigner" ] || continue
  ua_file="$UA_DIR/$(basename "$ua_path")"
  [ -f "$ua_file" ] || { echo "FATAL: $ua_file is missing from the installed unassigner" >&2; exit 1; }
  ua_got=$(sha256sum "$ua_file" | cut -d' ' -f1)
  if [ "$ua_got" != "$ua_want" ]; then
    echo "FATAL: unassigner at $UA_DIR is not the row-validation-patched build this pipeline is pinned to." >&2
    echo "       $(basename "$ua_path") ($ua_state) expected $ua_want got $ua_got" >&2
    echo "       Rebuild with: bash workflow/env/build_env.sh   (base commit $ua_commit)" >&2
    exit 1
  fi
  # Quiet on success: the recording block above already prints each hash. Only a mismatch, which
  # is printed on the failure path, needs to name a file here.
  ua_checked=$((ua_checked + 1))
done < "$UA_MANIFEST"
# A manifest with no unassigner rows would pass this guard without checking anything.
[ "$ua_checked" -gt 0 ] || { echo "FATAL: $UA_MANIFEST holds no unassigner rows" >&2; exit 1; }
echo "  guard: unassigner row-validation patch verified by content ($ua_checked files) at $UA_DIR"

[ -s "$REFERENCE" ] || { echo "FATAL: reference missing: $REFERENCE" >&2; exit 1; }
# grep -c prints its count and exits 1 when the count is zero, so `|| echo 0` would append a second zero
# and the result would read as non-empty. Mask the status only, never add a fallback value.
REF_N=$(grep -c '^>' "$REFERENCE" || true); REF_N=${REF_N:-0}
[ "$REF_N" -eq "$REF_RECORDS_EXPECTED" ] || { echo "FATAL: reference has $REF_N records, expected $REF_RECORDS_EXPECTED" >&2; exit 1; }
echo "  guard: reference $REF_N type strains"

## ------------------------------------------------------------------ select the in_family features
"$ENVBIN/python" - "$STAGE1" "$FASTA" "$OUTDIR/in_family.fasta" "$OUTDIR/in_family_ids.txt" <<'PY'
import csv, sys
stage1, fasta, out_fa, out_ids = sys.argv[1:5]
with open(stage1) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
if "verdict" not in (rows[0] if rows else {}):
    sys.exit("FATAL: stage1 table has no 'verdict' column")
want = {r["feature"] for r in rows if r["verdict"] == "in_family"}
with open(out_ids, "w") as fh:
    for f in sorted(want):
        fh.write(f + "\n")
kept, keep = 0, False
with open(fasta) as fh, open(out_fa, "w") as out:
    for line in fh:
        if line.startswith(">"):
            keep = line[1:].split()[0] in want
            if keep:
                kept += 1
        if keep:
            out.write(line)
print(f"  stage1 rows: {len(rows)}  in_family: {len(want)}  sequences recovered: {kept}")
if kept != len(want):
    # A zero recovery is a key-space disagreement rather than a missing sequence, so the two key
    # spaces are printed. The FASTA is keyed on the header's first whitespace-delimited token and
    # stage 1 is keyed on its own `feature` column; stage1_classify.R truncates the header to that
    # same token so the two agree.
    sample_want = sorted(want)[:3]
    sample_fa = []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                sample_fa.append(line[1:].split()[0])
                if len(sample_fa) == 3:
                    break
    sys.exit(f"FATAL: {len(want) - kept} in_family features have no sequence in {fasta}.\n"
             f"       stage1 'feature' keys: {sample_want}\n"
             f"       fasta first-token keys: {sample_fa}\n"
             f"       Where these are different key spaces, the join is wrong, not the FASTA.")
PY

## ------------------------------------------------------------- orientation
# Stage 1 admits a feature in either orientation (assignTaxonomy tryRC=TRUE), and every sequence search
# below this line reads the plus strand only: vsearch defaults to --strand plus, and unassigner builds its
# vsearch command with no strand key at all. A minus-strand query therefore fails to align and is recorded
# as ruled out of every species, which is a search failure wearing the costume of evidence.
#
# Orientation is a property of the query rather than of the search, so it is normalised once here
# patched at each call site. --strand both is not the remedy and is used nowhere here.
#   * vsearch --uchime_denovo rejects --strand outright, so the chimera filter is unreachable by any flag;
#   * adding a strand key inside unassigner makes HitExtender reject every row and silently fall through
#     to a semi-global realignment of the un-reversed query, which lowers identity without raising an error.
# Reverse-complementing the input itself is also closed: the feature id is the sha256 of the sequence
# (a downstream consumer), so re-minting would orphan every join keyed on it.
#
# --orient's wordlength (12) and its 4x word-count margin are vsearch DEFAULTS, not values chosen here
#. Do not pass --threads; vsearch warns that this command is single-threaded.
"$ENVBIN/vsearch" --orient "$OUTDIR/in_family.fasta" --db "$REFERENCE" \
    --fastaout   "$OUTDIR/in_family.oriented.fasta" \
    --notmatched "$OUTDIR/in_family.orient_undetermined.fasta" \
    --tabbedout  "$OUTDIR/in_family.orient.tsv" \
    --fasta_width 0 --quiet --no_progress 2>"$OUTDIR/orient.log" \
  || { echo "FATAL: vsearch --orient failed; see $OUTDIR/orient.log" >&2; exit 1; }

# Assertion: orientation must preserve the record set and resolve every record. Proven fail-capable on
# real data, not on a fixture: the same guard over the whole input fasta reports a non-zero reversed
# count, and on the deposited stage-2 input it reports 78,430 of 341,793 reversed with 0 undetermined.
# A non-zero undetermined count means a feature the reference cannot orient reached stage 2, which must
# stop the run rather than be searched in an unknown frame.
N_ORIENT=$(grep -c '^>' "$OUTDIR/in_family.oriented.fasta" || true); N_ORIENT=${N_ORIENT:-0}
N_UNDET=$(grep -c '^>' "$OUTDIR/in_family.orient_undetermined.fasta" || true); N_UNDET=${N_UNDET:-0}
N_SEL=$(grep -c '^>' "$OUTDIR/in_family.fasta" || true); N_SEL=${N_SEL:-0}
[ "$N_UNDET" -eq 0 ] || { echo "FATAL: $N_UNDET in_family features could not be oriented" >&2; exit 1; }
[ "$N_ORIENT" -eq "$N_SEL" ] || { echo "FATAL: orient wrote $N_ORIENT records from $N_SEL input" >&2; exit 1; }
N_FWD=$(awk -F'\t' '$2=="+"' "$OUTDIR/in_family.orient.tsv" | wc -l)
N_REV=$(awk -F'\t' '$2=="-"' "$OUTDIR/in_family.orient.tsv" | wc -l)
echo "  stage2: oriented $N_ORIENT features ($N_FWD forward, $N_REV reversed, $N_UNDET undetermined)"

N_IN=$(grep -c '^>' "$OUTDIR/in_family.fasta" || true)
if [ "${N_IN:-0}" -eq 0 ]; then
  echo "  stage2: no in_family features; writing empty summary and stopping cleanly"
  # The header is the schema classify.py writes and every consumer reads. It is spelled out here
  # rather than inferred, because the empty path is exactly where there are no rows to infer it from.
  printf 'query_id\tcall\tcompatible_species\n' > "$OUTDIR/stage2_summary.tsv"
  N_OUT=0
else
  ## ---------------------------------------------------------------- rule-out
  # No --soft_threshold  -> unassign's hard default min_id 0.975.
  # No --ref_mismatch_positions -> constant mismatch rate.
  # No --threshold -> the tool's documented default is the method.
  # classify.py spawns the `unassign` executable as a subprocess, so the environment's bin must be on
  # PATH. Prepending it is preferable to sourcing conda activate, which rewrites the shell and can mask
  # a failure in the surrounding script. It is set on the classify.py invocation itself, below. A
  # one-shot prefix on `mkdir` would affect nothing while reading as though PATH had been set for
  # the rest of the block.
  mkdir -p "$OUTDIR/batches"
  # The batch files are cut afresh on every run, so an earlier run's batch files are removed first:
  # a run with fewer batches would otherwise classify a leftover batch of other queries. The batch
  # summaries and their input records are kept, for the reuse test below.
  rm -f "${OUTDIR:?}"/batches/b*.fasta
  # Split by record, not by line: a fasta record spans several lines and a line-based split would cut
  # sequences in half.
  # Batches are cut from the ORIENTED file, so unassigner never sees a minus-strand query. N_IN above
  # deliberately still counts the raw selection, so the reconciliation below compares the batched output
  # against the unmodified in_family set and would catch a record lost in orientation.
  "$ENVBIN/python" - "$OUTDIR/in_family.oriented.fasta" "$OUTDIR/batches" "$BATCH" <<'PYSPLIT'
import os, sys
src, outdir, size = sys.argv[1], sys.argv[2], int(sys.argv[3])
n = idx = 0; out = None
for line in open(src):
    if line.startswith(">"):
        if n % size == 0:
            if out: out.close()
            out = open(os.path.join(outdir, f"b{idx:04d}.fasta"), "w"); idx += 1
        n += 1
    out.write(line)
if out: out.close()
print(f"  stage2: {n} features -> {idx} batch(es) of up to {size}")
PYSPLIT

  first=1; : > "$OUTDIR/stage2_summary.tsv.tmp"
  REF_SHA=$(sha256sum "$REFERENCE" | cut -d' ' -f1)
  for bf in "$OUTDIR/batches"/b*.fasta; do
    bn=$(basename "$bf" .fasta)
    bq=$(grep -c '^>' "$bf" || true)
    # RESUME: reuse a batch only where its query file and the reference are byte-identical to those
    # of the run that wrote its summary (the sha256 pair in $bn.inputs), and its row count
    # reconciles against its input.
    key="$(sha256sum "$bf" | cut -d' ' -f1) $REF_SHA"
    if [ -s "$OUTDIR/batches/$bn.summary.tsv" ]; then
      if [ "$(cat "$OUTDIR/batches/$bn.inputs" 2>/dev/null)" != "$key" ]; then
        echo "  stage2: batch $bn was classified from other queries or another reference -- re-running"
      else
        have=$(( $(wc -l < "$OUTDIR/batches/$bn.summary.tsv") - 1 ))
        if [ "$have" -eq "${bq:-0}" ]; then
          echo "  stage2: batch $bn already complete ($have rows, same queries and reference) -- reusing"
          if [ "$first" -eq 1 ]; then cat "$OUTDIR/batches/$bn.summary.tsv" >> "$OUTDIR/stage2_summary.tsv.tmp"; first=0
          else tail -n +2 "$OUTDIR/batches/$bn.summary.tsv" >> "$OUTDIR/stage2_summary.tsv.tmp"; fi
          continue
        fi
        echo "  stage2: batch $bn INCOMPLETE ($have of ${bq:-0}) -- re-running"
      fi
    fi
    echo "  stage2: batch $bn ($bq queries, jobs=$JOBS) $(date +%H:%M:%S)"
    PATH="$ENVBIN:$PATH" "$ENVBIN/python" "$REPO/workflow/classify.py" \
        "$bf" --reference "$REFERENCE" --output_dir "$OUTDIR/un_$bn" \
        --jobs "$JOBS" --summary "$OUTDIR/batches/$bn.summary.tsv.part"
    mv "$OUTDIR/batches/$bn.summary.tsv.part" "$OUTDIR/batches/$bn.summary.tsv"
    printf '%s\n' "$key" > "$OUTDIR/batches/$bn.inputs"
    rm -rf "$OUTDIR/un_$bn"
    if [ "$first" -eq 1 ]; then cat "$OUTDIR/batches/$bn.summary.tsv" >> "$OUTDIR/stage2_summary.tsv.tmp"; first=0
    else tail -n +2 "$OUTDIR/batches/$bn.summary.tsv" >> "$OUTDIR/stage2_summary.tsv.tmp"; fi
  done
  mv "$OUTDIR/stage2_summary.tsv.tmp" "$OUTDIR/stage2_summary.tsv"
  N_OUT=$(( $(wc -l < "$OUTDIR/stage2_summary.tsv") - 1 ))
fi

## ------------------------------------------------------------------ reconcile
# A silent drop here would read downstream as "ruled out of everything", i.e. as novelty.
if [ "$N_OUT" -ne "$N_IN" ]; then
  echo "FATAL: stage2 returned $N_OUT rows for $N_IN in_family features -- features were dropped" >&2
  exit 1
fi
echo "  stage2: reconciled $N_OUT rows against $N_IN in_family features"

## ------------------------------------------------------------------ provenance
{
  printf 'stage\tstage2_species_ruleout\n'
  printf 'stage1_table\t%s\n' "$(readlink -f "$STAGE1")"
  printf 'feature_fasta\t%s\n' "$(readlink -f "$FASTA")"
  printf 'in_family_features\t%s\n' "$N_IN"
  printf 'output_rows\t%s\n' "$N_OUT"
  printf 'reference\t%s\n' "$(readlink -f "$REFERENCE")"
  printf 'reference_records\t%s\n' "$REF_N"
  printf 'reference_md5\t%s\n' "$(md5sum "$REFERENCE" | cut -d' ' -f1)"
  printf 'tool\tunassigner\n'
  printf 'unassigner_path\t%s\n' "$("$ENVBIN/python" -c 'import unassigner,os;print(os.path.dirname(unassigner.__file__))')"
  printf 'unassigner_patched\trow_validation_present\n'
  printf 'vsearch\t%s\n' "$VS_OUT"
  printf 'threshold_mode\thard\n'
  printf 'min_id\t0.975_tool_default_not_passed\n'
  printf 'rate_model\tconstant\n'
  printf 'ruleout_cutoff\t0.5\n'
  printf 'jobs\t%s\n' "$JOBS"
  printf 'batch_size\t%s\n' "$BATCH"
  printf 'conda_env\t%s\n' "$ENVNAME"
  printf 'host\t%s\n' "$(hostname)"
  # Orientation is a method decision, so it is recorded rather than left to be inferred from the outputs.
  printf 'query_orientation\tvsearch_--orient\n'
  printf 'orient_reference\t%s\n' "$(readlink -f "$REFERENCE")"
  printf 'orient_wordlength\t12_vsearch_default\n'
  printf 'orient_margin\t4x_word_count_vsearch_builtin\n'
  printf 'oriented_forward\t%s\n' "${N_FWD:-0}"
  printf 'oriented_reverse\t%s\n' "${N_REV:-0}"
  printf 'oriented_undetermined\t%s\n' "${N_UNDET:-0}"
  printf 'orient_tabbedout_sha256\t%s\n' "$(sha256sum "$OUTDIR/in_family.orient.tsv" | cut -d' ' -f1)"
  printf 'strand_flag\tnot_passed_query_is_pre_oriented\n'
} > "$OUTDIR/stage2.provenance.tsv"

echo "  stage2: wrote $OUTDIR/stage2_summary.tsv"
