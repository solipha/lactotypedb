#!/usr/bin/env bash
# Stage 3 -- novelty as a filter cascade, then de novo clustering of the survivors.
#
# Novelty here means ruled out of every known species and surviving every artefact filter, rather than "matched
# nothing". The earlier definition conflated threshold artefacts with genuine novelty and called three
# quarters of the dataset novel.
#
# Input is the stage 2 not_assigned set: features that could not be attributed to any of the 460 family
# type strains. Each is then tested against the artefact classes that also produce an empty attribution,
# and every feature carries out the label of the filter it failed at, so a discarded feature is auditable
# rather than silently absent.
#
# Filters, in order:
#   a  chimera, second independent pass                 (built here; DADA2 removed chimeras upstream)
#   b  cross-study recurrence                            (satisfied upstream, where a study set supplies it)
#   c  matches an rrn copy of a type-strain genome      (needs --multicopy; skipped and logged if absent)
#   d  matches a non-type conspecific reference         (needs --conspecific; skipped and logged if absent)
#   e  ruled out by unassigner                          (this is the stage 2 input)
#   f  de novo clustering of the survivors              (vsearch --cluster_size --id 0.987)
#
# A filter that cannot run is reported as not applied. Skipping one without a record would let its artefact class
# pass through as novelty, which is the exact failure this stage exists to prevent.
set -euo pipefail

STAGE2=""; FASTA=""; OUTDIR=""; THREADS=8
MULTICOPY=""; CONSPECIFIC=""; ABUNDANCE=""; TYPESTRAINS=""; FALLBACK=""; FEATREGION=""
# Identity below which a candidate is FLAGGED as possibly not Lactobacillaceae at all. Stage 1 wrongly
# admits a small fraction of sibling-family features, which are then ruled out of every species and would
# surface as false novelty. Measured on real reads: at 92% this catches 70.7% of sibling features while
# flagging 0/270 true family members. It is a FLAG for inspection and never removes a feature -- 20.7% of
# siblings sit above the lowest true member, so no threshold separates the two cleanly.
FLOOR_FLAG=92.0
# Yarza et al. 2014, Nat Rev Microbiol 12:635-645, doi:10.1038/nrmicro3330, which gives 98.7% as the
# species boundary. The source is not Kim et al. 2014, which gives 98.65%, a different value, and this constant is not
# it. The two were named together here while classify_features_by_rank.py attributed 98.65 to Kim
# alone, so one number carried two origins and neither file could be checked against the other
CLUSTER_ID=0.987
# Filters c and d use unassigner's own documented hard min_id, because that is the threshold the feature
# was ruled out at in stage 2: the question these filters ask is whether an rrn copy or a conspecific
# would have crossed the same bar the type strain failed. It is not a free parameter, and a higher value
# silently disables both filters (at 0.995 the rescue is zero).
#
# The recorded rescue rate that calibrated this value was measured while the filters ran at vsearch's
# truncating search defaults, so it counted only the matches that search happened to reach. It is
# re-derived under the exhaustive search now applied below, and no rescue figure is quoted until it is
# (the rule defines the artefact and the artefact defines the number).
ARTEFACT_ID=0.975

while [ $# -gt 0 ]; do
  case "$1" in
    --stage2)      STAGE2=$2; shift 2 ;;
    --fasta)       FASTA=$2; shift 2 ;;
    --outdir)      OUTDIR=$2; shift 2 ;;
    --threads)     THREADS=$2; shift 2 ;;
    --multicopy)   MULTICOPY=$2; shift 2 ;;
    --conspecific) CONSPECIFIC=$2; shift 2 ;;
    --abundance)   ABUNDANCE=$2; shift 2 ;;
    --typestrains) TYPESTRAINS=$2; shift 2 ;;
    --fallback)    FALLBACK=$2; shift 2 ;;
    --featregion)  FEATREGION=$2; shift 2 ;;
    --floor-flag)  FLOOR_FLAG=$2; shift 2 ;;
    --env)         ENVNAME=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
ENVNAME=${ENVNAME:-ltdb_classifier}
[ -n "$STAGE2" ] && [ -n "$FASTA" ] && [ -n "$OUTDIR" ] || { echo "--stage2, --fasta and --outdir are required" >&2; exit 2; }
[ -s "$STAGE2" ] || { echo "FATAL: stage2 summary missing or empty: $STAGE2" >&2; exit 1; }

# Resolve the environment EXPLICITLY and fail loudly if the named env is absent. The previous form fell
# back to $HOME/miniconda3 whenever the miniforge copy was missing, which on another host silently points
# at another installation that may hold a different build. A wrong-but-present interpreter is worse
# than a missing one: it runs, and the run is unattributable.
ENVBIN=""
for root in "$HOME/miniforge3" "$HOME/miniconda3"; do
  if [ -x "$root/envs/$ENVNAME/bin/python" ]; then ENVBIN="$root/envs/$ENVNAME/bin"; break; fi
done
[ -n "$ENVBIN" ] || {
  echo "FATAL: conda env '$ENVNAME' not found under ~/miniforge3 or ~/miniconda3 on $(hostname)." >&2
  echo "       Pass --env with the env name for this machine (default: ltdb_classifier)." >&2
  exit 1; }
echo "  env: $ENVNAME -> $ENVBIN"
[ -x "$ENVBIN/vsearch" ] || { echo "FATAL: no vsearch in env $ENVNAME" >&2; exit 1; }
mkdir -p "$OUTDIR"

# No pipe: piping --version into head/grep closes the pipe, vsearch dies on SIGPIPE, and pipefail turns
# that into an abort (exit 141) that looks like a missing binary.
VS_RAW=$("$ENVBIN/vsearch" --version 2>&1 || true)
VS_OUT=${VS_RAW%%$'\n'*}
case "$VS_OUT" in
  *v2.31.*) echo "  guard: $VS_OUT" ;;
  *) echo "FATAL: vsearch must be 2.31.x, found: $VS_OUT" >&2; exit 1 ;;
esac

# grep -c prints its count and exits 1 when that count is zero. `|| echo 0` would then emit a second
# zero and the value would read as non-empty. Mask the exit status only.
count_fasta () {
  local n
  [ -s "$1" ] || { echo 0; return; }
  n=$(grep -c '^>' "$1" 2>/dev/null || true)
  echo "${n:-0}"
}

## ------------------------------------------------------------------ candidates = stage 2 not_assigned
"$ENVBIN/python" - "$STAGE2" "$FASTA" "$OUTDIR/candidates.fasta" "$ABUNDANCE" <<'PY'
import csv, sys
stage2, fasta, out_fa, abund_fp = sys.argv[1], sys.argv[2], sys.argv[3], (sys.argv[4] or "")
with open(stage2) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
if rows and "call" not in rows[0]:
    sys.exit("FATAL: stage2 summary has no 'call' column")
want = {r["query_id"] for r in rows if r["call"] == "not_assigned"}
# vsearch --cluster_size orders by abundance. Without a size annotation every sequence is size=1 and the
# ordering silently degrades to input order, which makes the centroid choice an artefact of file order.
sizes = {}
if abund_fp:
    with open(abund_fp) as fh:
        rd = csv.reader(fh, delimiter="\t")
        for row in rd:
            if len(row) >= 2 and row[0] != "feature":
                try: sizes[row[0]] = int(row[1])
                except ValueError: pass
kept, keep, name = 0, False, None
with open(fasta) as fh, open(out_fa, "w") as out:
    for line in fh:
        if line.startswith(">"):
            name = line[1:].split()[0]
            keep = name in want
            if keep:
                kept += 1
                out.write(f">{name};size={sizes.get(name, 1)}\n" if sizes else f">{name}\n")
            continue
        if keep:
            out.write(line)
print(f"  stage2 rows: {len(rows)}  not_assigned (novel candidates): {len(want)}  sequences recovered: {kept}")
if kept != len(want):
    sys.exit(f"FATAL: {len(want)-kept} candidates have no sequence in the fasta")
print(f"  abundance annotations: {'yes, ' + str(len(sizes)) + ' features' if sizes else 'NONE -- cluster_size ordering degrades to input order'}")
PY

N_CAND=$(count_fasta "$OUTDIR/candidates.fasta")
echo "  stage3: $N_CAND novel candidates entering the cascade"

## ------------------------------------------------------- orientation control
# Every search below reads the plus strand only, so a minus-strand candidate cannot match its own type
# strain and emerges as false novelty. Stage 2 normalises orientation and hands this stage the oriented
# file; this guard exists to catch a CALLER that does not, and it sits upstream of all four searches
# rather than downstream of them, because a control placed after the step it protects passes vacuously
#
# Proven fail-capable on real data: on the deposited un-oriented candidate set it reports 54.2% reverse,
# and on the oriented file it reports zero. It is not a check that can only pass.
# A path that was SUPPLIED but does not resolve is a confirmed failure, not an absent input, and the
# two must not share a branch. Checking -n alone sent a missing file into vsearch,
# whose failure was then reported as "orientation control could not run on candidates.fasta" -- a
# message that blames the query set for a broken reference path.
if [ -n "$TYPESTRAINS" ] && [ ! -s "$TYPESTRAINS" ]; then
  echo "FATAL: --typestrains was supplied but is missing or empty: $TYPESTRAINS" >&2
  exit 1
fi
if [ "${N_CAND:-0}" -gt 0 ] && [ -n "$TYPESTRAINS" ]; then
  "$ENVBIN/vsearch" --orient "$OUTDIR/candidates.fasta" --db "$TYPESTRAINS" \
      --tabbedout "$OUTDIR/candidates.orient.tsv" --quiet --no_progress 2>>"$OUTDIR/vsearch.log" \
    || { echo "FATAL: orientation control could not run on candidates.fasta" >&2; exit 1; }
  N_NOTFWD=$(awk -F'\t' '$2!="+"' "$OUTDIR/candidates.orient.tsv" | wc -l)
  if [ "${N_NOTFWD:-0}" -ne 0 ]; then
    echo "FATAL: $N_NOTFWD of $N_CAND candidates are not plus-oriented. Stage 3 must be given the" >&2
    echo "       stage-2 in_family.oriented.fasta, not the raw input fasta." >&2
    exit 1
  fi
  echo "  stage3: orientation control passed ($N_CAND candidates, all plus)"
else
  echo "  stage3: orientation control NOT APPLIED (no --typestrains reference supplied)"
fi
if [ "${N_CAND:-0}" -eq 0 ]; then
  echo "  stage3: nothing to do"
  printf 'feature\tfate\tdetail\n' > "$OUTDIR/stage3_fate.tsv"
  exit 0
fi

## ------------------------------------------------------------------ filter a: chimera, second pass
# DADA2 removed chimeras upstream by a different algorithm. An independent pass is cheap and catches a
# class the first pass models differently; a chimera between two real family members looks exactly like
# a novel intermediate.
# uchime classifies into THREE categories: chimeric, non-chimeric, and BORDERLINE. Without --borderline
# the borderline set is written to neither output and silently disappears from the cascade -- measured at
# 45/2,279 (2.0%) on a 100k run. They are captured here and treated as not confidently non-chimeric:
# a borderline chimera surfacing as a novel candidate is exactly the false novelty this stage exists to
# prevent, so they are excluded from the candidate set and recorded under their own fate.
# Orientation note, so this is not re-opened later as an unfixed call site: vsearch 2.31.0's
# --uchime_denovo takes NO --strand option and exits with "Invalid option(s): --strand" if given one.
# Filter a is therefore correctable by normalising the input orientation upstream, which stage 2
# now does. Verified against the pinned binary, not assumed from documentation.
"$ENVBIN/vsearch" --uchime_denovo "$OUTDIR/candidates.fasta" \
    --nonchimeras "$OUTDIR/nonchimeric.fasta" \
    --chimeras "$OUTDIR/chimeric.fasta" \
    --borderline "$OUTDIR/borderline.fasta" \
    --threads "$THREADS" --quiet 2>"$OUTDIR/uchime.log" || true
N_CHIM=$(count_fasta "$OUTDIR/chimeric.fasta")
N_NONCHIM=$(count_fasta "$OUTDIR/nonchimeric.fasta")
N_BORD=$(count_fasta "$OUTDIR/borderline.fasta")
echo "  filter a (chimera 2nd pass): removed $N_CHIM chimeric + $N_BORD borderline, retained $N_NONCHIM"
# Every candidate must land in exactly one of the three buckets, or uchime dropped something unrecorded.
if [ $((N_CHIM + N_NONCHIM + N_BORD)) -ne "$N_CAND" ]; then
  echo "FATAL: chimera pass accounts for $((N_CHIM + N_NONCHIM + N_BORD)) of $N_CAND candidates" >&2
  exit 1
fi

## ------------------------------------------------------------------ filters c and d: artefact references
run_artefact_filter () {   # $1 label  $2 reference  $3 input fasta  $4 output prefix
  local label=$1 ref=$2 infa=$3 pref=$4
  if [ -z "$ref" ]; then
    echo "  filter $label: NOT APPLIED (no reference supplied)"
    cp "$infa" "$pref.survivors.fasta"; : > "$pref.matched.tsv"; return
  fi
  if [ ! -s "$ref" ]; then echo "FATAL: filter $label reference missing: $ref" >&2; exit 1; fi
  # --maxaccepts 0 --maxrejects 0 forces an exhaustive search. These filters are EXCLUSION tests:
  # the verdict is --notmatched, and only a feature that reaches it can be called novel. Under
  # vsearch's defaults the search stops after 1 accept or 32 rejects, so a reference the search never
  # examined is indistinguishable from a reference that holds no match, and absence of a hit is then
  # published as evidence that the feature is not an artefact. The defaults are
  # calibrated for finding a good hit quickly, which is a different rule from proving none exists, so
  # they do not carry to this one. The family-floor search below already runs
  # exhaustively for the same reason.
  "$ENVBIN/vsearch" --usearch_global "$infa" --db "$ref" --id "$ARTEFACT_ID" \
      --maxaccepts 0 --maxrejects 0 \
      --userout "$pref.matched.tsv" --userfields 'query+target+id' \
      --notmatched "$pref.survivors.fasta" --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log"
  # The count is over distinct queries rather than over output rows. Under the exhaustive search
  # above, --userout writes one row per accepted target, so a query matching forty rrn copies
  # contributes forty rows and a line count reports a removal figure several times the number of
  # features withdrawn. The family-floor block below reduces per feature for the same reason. The
  # survivor set comes from --notmatched and is already per query, so the reported count was the
  # only figure at risk.
  local m; m=$(cut -f1 "$pref.matched.tsv" | sort -u | wc -l)
  local rows; rows=$(wc -l < "$pref.matched.tsv")
  echo "  filter $label: removed $m feature(s) at >= ${ARTEFACT_ID} identity (from $rows match rows)"
}
run_artefact_filter c "$MULTICOPY"  "$OUTDIR/nonchimeric.fasta"    "$OUTDIR/filter_c"
run_artefact_filter d "$CONSPECIFIC" "$OUTDIR/filter_c.survivors.fasta" "$OUTDIR/filter_d"

## ------------------------------------------------------------------ filter g: described, unrepresented
# Five described species have no full-length type-strain 16S in the reference, so a read from one of
# them is ruled out of every reference species and arrives here looking novel. That is reference
# incompleteness, not novelty, and it is the same class of artefact as filters c and d.
#
# LactoTypeDB emits their per-region inserts for exactly this second-pass use and states the rule in
# outputs/v1.0.0/regions/README.md: screen against the reference first, and only then against the
# matching region's fallback. The inserts are never added to the reference. They failed its own
# admission gates, and a primer-flanked insert is not a full-length type-strain sequence.
#
# The screen is PER REGION and cannot be otherwise: an insert extracted between one primer pair is not
# comparable with a read amplified by another. A survivor whose region is unknown is left in place rather
# than screened against an arbitrary region, because a wrong-region comparison would rescue on a
# coincidence.
#
# Identity is ARTEFACT_ID, the bar the feature was ruled out at in stage 2, for the same reason filters
# c and d use it: the question is whether this sequence would have crossed the bar the type strain
# failed. It is not a free parameter.
#
# Strictly reductive. This filter moves features out of the novelty pool and never into it.
run_fallback_filter () {   # $1 input fasta  $2 output prefix
  local infa=$1 pref=$2
  if [ -z "$FALLBACK" ]; then
    echo "  filter g: NOT APPLIED (no --fallback directory supplied)"
    cp "$infa" "$pref.survivors.fasta"; : > "$pref.matched.tsv"; return
  fi
  [ -d "$FALLBACK" ] || { echo "FATAL: filter g fallback directory missing: $FALLBACK" >&2; exit 1; }
  # Without a region map every survivor's region is unknown and the filter would silently screen
  # nothing while reporting that it ran, which is worse than not running it.
  [ -s "${FEATREGION:-}" ] || { echo "FATAL: filter g requires --featregion" >&2; exit 1; }

  mkdir -p "$pref.byregion"
  FALLBACK="$FALLBACK" FEATREGION="$FEATREGION" python3 - "$infa" "$pref" <<'PY'
import os, sys
infa, pref = sys.argv[1], sys.argv[2]
fb, fr = os.environ["FALLBACK"], os.environ["FEATREGION"]
ids, order = set(), []
name = None
seqs = {}
for line in open(infa):
    if line.startswith(">"):
        name = line[1:].split()[0].split(";")[0]
        ids.add(name); order.append(name); seqs[name] = []
    elif name:
        seqs[name].append(line.strip())
have = {r[:-6] for r in os.listdir(fb) if r.endswith(".fasta")}
region = {}
with open(fr) as fh:
    head = fh.readline().rstrip("\n").split("\t")
    i_f, i_r = head.index("feat_id"), head.index("region")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) > max(i_f, i_r) and p[i_f] in ids:
            region[p[i_f]] = p[i_r]
counts = {}
for f in order:
    r = region.get(f)
    if not r or r not in have:
        continue
    counts.setdefault(r, []).append(f)
for r, fs in sorted(counts.items()):
    with open(f"{pref}.byregion/{r}.fasta", "w") as fh:
        for f in fs:
            fh.write(f">{f}\n{''.join(seqs[f])}\n")
unknown = sum(1 for f in order if region.get(f) not in have)
print(f"  filter g: {len(order)} survivors; "
      f"{len(order)-unknown} carry a region with a fallback file, {unknown} do not and are left alone")
for r, fs in sorted(counts.items()):
    print(f"      {r}: {len(fs)}")
PY

  : > "$pref.matched.tsv"
  for rf in "$pref.byregion"/*.fasta; do
    [ -e "$rf" ] || continue
    local reg; reg=$(basename "$rf" .fasta)
    local ref="$FALLBACK/$reg.fasta"
    [ -s "$ref" ] || continue
    "$ENVBIN/vsearch" --usearch_global "$rf" --db "$ref" --id "$ARTEFACT_ID" \
        --maxaccepts 0 --maxrejects 0 \
        --userout "$pref.$reg.matched.tsv" --userfields 'query+target+id' \
        --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log"
    cat "$pref.$reg.matched.tsv" >> "$pref.matched.tsv"
  done

  python3 - "$infa" "$pref" <<'PY'
import sys
infa, pref = sys.argv[1], sys.argv[2]
matched = set()
try:
    for line in open(f"{pref}.matched.tsv"):
        p = line.rstrip("\n").split("\t")
        if p and p[0]:
            matched.add(p[0].split(";")[0])
except FileNotFoundError:
    pass
keep, name = [], None
with open(f"{pref}.survivors.fasta", "w") as out:
    drop = False
    for line in open(infa):
        if line.startswith(">"):
            name = line[1:].split()[0].split(";")[0]
            drop = name in matched
            if not drop:
                out.write(line)
        elif not drop:
            out.write(line)
print(f"  filter g: removed {len(matched)} feature(s) as described-but-unrepresented species")
PY
}
run_fallback_filter "$OUTDIR/filter_d.survivors.fasta" "$OUTDIR/filter_g"

SURVIVORS="$OUTDIR/filter_g.survivors.fasta"
N_SURV=$(count_fasta "$SURVIVORS")
echo "  stage3: $N_SURV survivors reach clustering"

## ------------------------------------------------------------------ filter f: de novo clustering
if [ "$N_SURV" -gt 0 ]; then
  "$ENVBIN/vsearch" --cluster_size "$SURVIVORS" --id "$CLUSTER_ID" \
      --centroids "$OUTDIR/cluster_centroids.fasta" \
      --uc "$OUTDIR/clusters.uc" \
      --sizein --sizeout --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log"
  N_CLUST=$(count_fasta "$OUTDIR/cluster_centroids.fasta")
else
  : > "$OUTDIR/clusters.uc"; : > "$OUTDIR/cluster_centroids.fasta"; N_CLUST=0
fi
echo "  filter f: $N_SURV survivors -> $N_CLUST clusters at ${CLUSTER_ID}"

## ------------------------------------------------------------------ family-floor FLAG (not a filter)
if [ -n "$TYPESTRAINS" ]; then
  [ -s "$TYPESTRAINS" ] || { echo "FATAL: --typestrains missing: $TYPESTRAINS" >&2; exit 1; }
  # --id 0 so every candidate gets its best identity reported, including the distant ones the flag exists
  # to surface. Filtering here would hide exactly the features being looked for.
  "$ENVBIN/vsearch" --usearch_global "$OUTDIR/candidates.fasta" --db "$TYPESTRAINS" \
      --id 0.0 --maxaccepts 0 --maxrejects 0 --top_hits_only \
      --userout "$OUTDIR/floor_identity.tsv" --userfields 'query+id' \
      --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log" || true
  # Reduce to the best identity per FEATURE first: --top_hits_only emits one row per tied top hit, so
  # counting rows reports several times the true number of flagged features.
  n_flag=$(awk -F'\t' -v F="$FLOOR_FLAG" '
      {k=$1; sub(/;.*/,"",k); v=$2+0; if(!(k in best) || v>best[k]) best[k]=v}
      END{n=0; for(k in best) if(best[k]<F) n++; print n+0}' "$OUTDIR/floor_identity.tsv" 2>/dev/null || true)
  n_flag=${n_flag:-0}
  echo "  family-floor flag (<${FLOOR_FLAG}% to type strains): $n_flag candidate(s) flagged for inspection"

  # A candidate that returns NO alignment row at --id 0.0 has not been measured as distant; it has not
  # been measured at all. Downstream, the rank rule treats a blank identity and a low identity as the same
  # outcome, so an unmeasured feature is published as "not this family". That is an absent measurement
  # being reported as a finding, and it must stop the run.
  #
  # This also closes the swallowed-failure hole above: the search carries "|| true", so a dead vsearch
  # would otherwise leave an empty table and be read as "nothing aligned".
  #
  # Proven fail-capable on the deposited production data, which is the input the defect lives in: 36,824
  # of 122,576 candidates have no row here, so this FATALs on the pre-fix artefact. On oriented input the
  # same check returns zero, so it reaches both verdicts.
  n_missing=$(awk -F'\t' '
      NR==FNR {if($0 ~ /^>/){k=substr($0,2); sub(/[ \t].*/,"",k); sub(/;.*/,"",k); cand[k]=1} next}
      {k=$1; sub(/;.*/,"",k); seen[k]=1}
      END{n=0; for(k in cand) if(!(k in seen)) n++; print n+0}' \
      "$OUTDIR/candidates.fasta" "$OUTDIR/floor_identity.tsv")
  if [ "${n_missing:-0}" -ne 0 ]; then
    echo "FATAL: $n_missing of $N_CAND candidates returned no alignment row in the family-floor search." >&2
    echo "       An unmeasured identity must not be emitted as a below-floor verdict. Check that the" >&2
    echo "       candidates are plus-oriented and that the family-floor search completed." >&2
    exit 1
  fi
  echo "  family-floor coverage: all $N_CAND candidates carry a measured identity"
else
  : > "$OUTDIR/floor_identity.tsv"
  echo "  family-floor flag: NOT APPLIED (no --typestrains supplied)"
fi

## ------------------------------------------------------------------ per-feature fate
"$ENVBIN/python" - "$OUTDIR" "$FLOOR_FLAG" <<'PY'
import os, sys, csv
d = sys.argv[1]
floor = float(sys.argv[2]) if len(sys.argv) > 2 else None
def ids(fp):
    out = set()
    if os.path.exists(fp):
        for line in open(fp):
            if line.startswith(">"):
                out.add(line[1:].split()[0].split(";")[0])
    return out
def pairs(fp):
    """query -> "target@identity" for its best match, not its last.

    The filters search exhaustively, so one query has a row per accepted target and keeping whichever
    arrived last names an arbitrary member of the match set. The fate itself is a membership test and is
    unaffected, but this string reports why a feature was withdrawn and should name the match that
    withdrew it. Mirrors the per-feature maximum taken for best_id below.
    """
    out, best = {}, {}
    if os.path.exists(fp):
        for line in open(fp):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                k = p[0].split(";")[0]
                try:
                    v = float(p[2])
                except ValueError:
                    continue
                if k not in best or v > best[k]:
                    best[k] = v
                    out[k] = f"{p[1]}@{p[2]}"
    return out
cand = ids(os.path.join(d, "candidates.fasta"))
chim = ids(os.path.join(d, "chimeric.fasta"))
bord = ids(os.path.join(d, "borderline.fasta"))
mc   = pairs(os.path.join(d, "filter_c.matched.tsv"))
cons = pairs(os.path.join(d, "filter_d.matched.tsv"))
# Filter g. The detail is the fallback header, whose first '|'-delimited field is the species,
# so a rescued feature names the described species it was withdrawn to, not merely a fate.
fallb = pairs(os.path.join(d, "filter_g.matched.tsv"))
best_id = {}
fid = os.path.join(d, "floor_identity.tsv")
if os.path.exists(fid):
    for line in open(fid):
        q = line.rstrip("\n").split("\t")
        if len(q) >= 2:
            k = q[0].split(";")[0]
            try: v = float(q[1])
            except ValueError: continue
            if k not in best_id or v > best_id[k]: best_id[k] = v
clust = {}
uc = os.path.join(d, "clusters.uc")
if os.path.exists(uc):
    for line in open(uc):
        p = line.rstrip("\n").split("\t")
        if p and p[0] in ("S", "H") and len(p) >= 9:
            clust[p[8].split(";")[0]] = p[1]
rows = []
for f in sorted(cand):
    if f in chim:   fate, detail = "removed_chimera", "uchime_denovo_2nd_pass"
    elif f in bord: fate, detail = "removed_borderline_chimera", "uchime_denovo_borderline"
    elif f in mc:   fate, detail = "removed_multicopy_rrn", mc[f]
    elif f in cons: fate, detail = "removed_nontype_conspecific", cons[f]
    elif f in fallb:fate, detail = "removed_unrepresented_species", fallb[f]
    elif f in clust:fate, detail = "novel_candidate_clustered", f"cluster_{clust[f]}"
    else:           fate, detail = "novel_candidate_unclustered", ""
    ident = best_id.get(f)
    # The flag marks a candidate as possibly not Lactobacillaceae at all. It never changes the fate.
    flag = "" if ident is None or floor is None else ("flag_below_family_floor" if ident < floor else "")
    rows.append((f, fate, detail, "" if ident is None else f"{ident:.1f}", flag))
with open(os.path.join(d, "stage3_fate.tsv"), "w", newline="") as fh:
    # lineterminator is explicit: csv.writer defaults to CRLF, which leaves a bare CR as the last
    # field for any shell consumer and makes an empty trailing column read as non-empty.
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["feature", "fate", "detail", "identity_to_type_strains", "flag"])
    w.writerows(rows)
n_flag = sum(1 for r in rows if r[4])
if n_flag:
    print(f"    flagged below the family floor (reported, NOT removed): {n_flag}")
if len(rows) != len(cand):
    sys.exit(f"FATAL: fate table has {len(rows)} rows for {len(cand)} candidates")
from collections import Counter
for k, v in sorted(Counter(r[1] for r in rows).items()):
    print(f"    {k}: {v}")
print(f"  stage3: fate recorded for all {len(rows)} candidates")
PY

## ------------------------------------------------------------------ provenance
{
  printf 'stage\tstage3_novelty_cascade\n'
  printf 'stage2_summary\t%s\n' "$(readlink -f "$STAGE2")"
  printf 'novel_candidates_in\t%s\n' "$N_CAND"
  printf 'filter_a_chimera_removed\t%s\n' "$N_CHIM"
  printf 'filter_a_borderline_removed\t%s\n' "$N_BORD"
  printf 'filter_b_cross_study\tsatisfied_upstream_recruitment_arm\n'
  printf 'filter_c_multicopy_reference\t%s\n' "${MULTICOPY:-NOT_APPLIED}"
  printf 'filter_d_conspecific_reference\t%s\n' "${CONSPECIFIC:-NOT_APPLIED}"
  printf 'filter_g_fallback_regions\t%s\n' "${FALLBACK:-NOT_APPLIED}"
  printf 'filter_g_feature_region_map\t%s\n' "${FEATREGION:-NOT_APPLIED}"
  printf 'filter_e_ruleout\tstage2_unassigner_hard_0.975_constant\n'
  printf 'artefact_identity\t%s\n' "$ARTEFACT_ID"
  printf 'cluster_identity\t%s\n' "$CLUSTER_ID"
  printf 'clusters\t%s\n' "$N_CLUST"
  printf 'survivors_to_clustering\t%s\n' "$N_SURV"
  printf 'abundance_table\t%s\n' "${ABUNDANCE:-NONE}"
  printf 'vsearch\t%s\n' "$VS_OUT"
  printf 'threads\t%s\n' "$THREADS"
  printf 'host\t%s\n' "$(hostname)"
  # Orientation: stage 3 does not orient, it REQUIRES pre-oriented input and verifies it. Recorded so a
  # later reader can tell an oriented run from an un-oriented one without re-deriving it from the fasta.
  printf 'query_orientation\tvsearch_--orient_upstream_stage2\n'
  printf 'strand_flag\tnot_passed_query_is_pre_oriented\n'
  printf 'candidates_orient_reverse\t%s\n' "${N_NOTFWD:-0}"
  printf 'filter_a_strand_support\tuchime_denovo_has_no_strand_option_vsearch_2.31.0\n'
  printf 'family_floor_unmeasured\t%s\n' "${n_missing:-0}"
} > "$OUTDIR/stage3.provenance.tsv"

echo "  stage3: wrote $OUTDIR/stage3_fate.tsv"
