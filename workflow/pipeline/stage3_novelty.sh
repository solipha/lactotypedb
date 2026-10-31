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
#   a  chimera                                           (read from pipeline/chimera_screen.py, which
#                                                         screens every variant of the study per sample;
#                                                         needs --chimera-calls, not applied if absent)
#   b  cross-study recurrence                            (satisfied upstream, where a study set supplies it)
#   g  matches the per-region insert of a described species the reference cannot represent
#                                                        (needs --fallback and --featregion; a match is
#                                                         returned to step 4 as that species)
#   c  matches an rrn copy of a type-strain genome      (needs --multicopy; skipped and logged if absent)
#   d  matches a non-type conspecific reference         (needs --conspecific; skipped and logged if absent)
#   e  ruled out by unassigner                          (this is the stage 2 input)
#   f  de novo clustering of the survivors              (vsearch --cluster_size --id 0.987)
#
# A filter that cannot run is reported as not applied. Skipping one without a record would let its artefact class
# pass through as novelty, which is the exact failure this stage exists to prevent.
set -euo pipefail
# shellcheck disable=SC1091
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/repo_root.sh"
REPO="$(ltdb_repo_root "$(dirname "${BASH_SOURCE[0]}")")" || exit 1

STAGE2=""; FASTA=""; OUTDIR=""; THREADS=8
MULTICOPY=""; CONSPECIFIC=""; ABUNDANCE=""; TYPESTRAINS=""; FALLBACK=""; FEATREGION=""
CHIMERA_CALLS=""; ABSTAINING=""
# Identity below which a candidate is FLAGGED as possibly not Lactobacillaceae at all. Stage 1 wrongly
# admits a small fraction of sibling-family features, which are then ruled out of every species and would
# surface as false novelty. Measured on real reads: at 92% this catches 70.7% of sibling features while
# flagging 0/270 true family members. It is a FLAG for inspection and never removes a feature -- 20.7% of
# siblings sit above the lowest true member, so no threshold separates the two cleanly. This is the
# low-identity flag threshold, set with --low-identity-flag. It is a different quantity from the 86.5%
# family boundary that step 4 applies.
LOW_ID_FLAG=92.0
# Yarza et al. 2014, Nat Rev Microbiol 12:635-645, doi:10.1038/nrmicro3330, which gives 98.7% as the
# species clustering threshold. The source is not Kim et al. 2014, which gives 98.65%, a different value, and this constant is not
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
    --chimera-calls) CHIMERA_CALLS=$2; shift 2 ;;
    --abstaining)  ABSTAINING=$2; shift 2 ;;
    --low-identity-flag) LOW_ID_FLAG=$2; shift 2 ;;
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
mapfile -t CONDA_ROOTS < <(ltdb_conda_roots)
for root in "${CONDA_ROOTS[@]}"; do
  if [ -x "$root/envs/$ENVNAME/bin/python" ]; then ENVBIN="$root/envs/$ENVNAME/bin"; break; fi
done
[ -n "$ENVBIN" ] || {
  echo "FATAL: conda env '$ENVNAME' not found under ${CONDA_ROOTS[*]} on $(hostname)." >&2
  echo "       Pass --env with the env name for this machine (default: ltdb_classifier)." >&2
  exit 1; }
echo "  env: $ENVNAME -> $ENVBIN"
[ -x "$ENVBIN/vsearch" ] || { echo "FATAL: no vsearch in env $ENVNAME" >&2; exit 1; }
mkdir -p "$OUTDIR"
# Every file this stage writes is removed first, so a folder used before holds only this run's files
# whichever exit the run takes. Step 4 reads two of them, the provenance record and filter g's
# matches, and stops where the record is absent. floor_identity.tsv is the name a v1.0.0 run gave
# type_strain_identity.tsv, removed so a later reader cannot take it for this run's table. The
# nearest_type_strain tables belong to a later step and are left in place.
rm -rf "${OUTDIR:?}/stage3.provenance.tsv" "${OUTDIR:?}/stage3_fate.tsv" "${OUTDIR:?}/vsearch.log" \
  "${OUTDIR:?}/candidates.fasta" "${OUTDIR:?}/candidates.orient.tsv" "${OUTDIR:?}/chimeric.fasta" \
  "${OUTDIR:?}/nonchimeric.fasta" "${OUTDIR:?}/cluster_centroids.fasta" "${OUTDIR:?}/clusters.uc" \
  "${OUTDIR:?}"/fallback_all.* "${OUTDIR:?}/fallback_screen_all.tsv" \
  "${OUTDIR:?}"/filter_[cdg].matched.tsv "${OUTDIR:?}"/filter_[cdg].survivors.fasta \
  "${OUTDIR:?}/type_strain_identity.tsv" "${OUTDIR:?}/floor_identity.tsv"

# No pipe: piping --version into head/grep closes the pipe, vsearch dies on SIGPIPE, and pipefail turns
# that into an abort (exit 141) that looks like a missing binary.
VS_OUT=$(ltdb_check_vsearch "$ENVBIN/vsearch") || exit 1
echo "  guard: $VS_OUT"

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
## ------------------------------------------------------------------ filter g: described, unrepresented
# Seven described type strains have no full-length type-strain 16S in the reference. A read from one
# of them is either ruled out of every reference species, and arrives here as an empty set, or is
# compatible with siblings of its own genus, and reaches step 4 as a set the true species is absent
# from. Both are reference incompleteness. LactoTypeDB emits per-region inserts for those names, and
# the release's regions/README.md states the rule this step applies. The inserts are never added to
# the reference. They failed its admission gates, and a primer-flanked insert is not a full-length
# type-strain sequence.
#
# Every in-family query is screened, and the per-query result is written to fallback_screen_all.tsv
# for step 4, which adds a matched name to a non-empty compatible set. Among the empty sets, filter g
# runs before filters c and d. A fallback insert can be cut from the abstaining name's own type
# genome, whose rrn copies the multicopy set also holds, so filter c run first withdraws that
# species' reads as a further rrn copy rather than returning them as the species.
#
# The screen is per region. An insert extracted between one primer pair is not comparable with a
# read amplified by another, so a query whose region is unknown, or whose region carries no fallback
# file, is recorded as such and not screened.
#
# An abstaining type strain with no insert at a region is searched there through the rrn copies of
# its type genome that the multicopy set holds. Each copy is cut to the region's insert by the primer
# rule that cut the inserts (src/fallback.py cut_region) and written into the region's search file in
# the inserts' header form with multicopy_rrn as the source. A copy that yields no insert is left
# out, so a strain with no such copy stays untested at that region. Filter c would otherwise withdraw
# that strain's variants as further rrn copies, since it searches the same copies with no coverage
# requirement.
#
# Identity is ARTEFACT_ID, the bar the feature was ruled out at in stage 2, for the same reason
# filters c and d use it. The question is whether this sequence would have crossed the bar the type
# strain failed.
run_fallback_filter () {   # $1 input fasta  $2 output prefix
  local infa=$1 pref=$2
  if [ -z "$FALLBACK" ]; then
    echo "  fallback screen: NOT APPLIED (no --fallback directory supplied)"
    cp "$infa" "$pref.survivors.fasta"; : > "$pref.matched.tsv"; return
  fi
  [ -d "$FALLBACK" ] || { echo "FATAL: filter g fallback directory missing: $FALLBACK" >&2; exit 1; }
  # Without a region map every survivor's region is unknown and the filter would silently screen
  # nothing while reporting that it ran, which is worse than not running it.
  [ -s "${FEATREGION:-}" ] || { echo "FATAL: the fallback screen requires --featregion" >&2; exit 1; }

  # The search below reads every file in this folder, so it is emptied first and holds only the
  # regions of this run's queries, whatever an earlier run into the same output directory left.
  rm -rf "$pref.byregion"
  mkdir -p "$pref.byregion"
  FALLBACK="$FALLBACK" FEATREGION="$FEATREGION" ABSTAINING="${ABSTAINING:-}" MULTICOPY="${MULTICOPY:-}" \
    LTDB_SRC="$REPO/src" "$ENVBIN/python" - "$infa" "$pref" <<'PY'
import csv, os, sys
infa, pref = sys.argv[1], sys.argv[2]
fb, fr = os.environ["FALLBACK"], os.environ["FEATREGION"]
sys.path.insert(0, os.environ["LTDB_SRC"])
import fallback  # noqa: E402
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
abstaining, copies = set(), {}
if os.environ.get("ABSTAINING"):
    with open(os.environ["ABSTAINING"], newline="") as fh:
        abstaining = {r["name"] for r in csv.DictReader(fh) if r["status"] == "abstained"}
if os.environ.get("MULTICOPY") and abstaining:
    cur = None
    for line in open(os.environ["MULTICOPY"]):
        line = line.rstrip("\n")
        if line.startswith(">"):
            rid, _, sp = line[1:].partition(" ")
            cur = copies.setdefault(sp, []) if sp in abstaining else None
            if cur is not None:
                cur.append([rid, ""])
        elif cur is not None:
            cur[-1][1] += line.strip()
primers = {p["region"]: p for p in fallback.load_primers()}
for r in sorted(counts):
    inserts = open(os.path.join(fb, f"{r}.fasta")).read()
    names = {l[1:].split("|")[0].replace("_", " ").strip() for l in inserts.splitlines() if l.startswith(">")}
    lacking = [sp for sp in sorted(copies) if sp not in names]
    if lacking and r not in primers:
        sys.exit(f"FATAL: {fallback.PRIMERS_TSV} defines no primers for {r}, so the rrn copies of "
                 f"{lacking} cannot be cut to its insert")
    extra = []
    if lacking:
        fwd, rev = fallback.region_tiers(primers[r])
        for sp in lacking:
            for rid, sq in copies[sp]:
                ins = fallback.cut_region(sq.upper(), fwd, rev)[0]
                if ins is not None:
                    extra.append((sp, rid, ins))
    with open(f"{pref}.byregion/{r}.db.fa", "w") as out:
        out.write(inserts)
        for sp, rid, ins in extra:
            locus, _, acc = rid.rpartition("|")
            out.write(f">{sp.replace(' ', '_')}|multicopy_rrn|{acc}|{locus}|region={r}\n{ins}\n")
    if extra:
        print(f"      {r}: the search adds {len(extra)} inserts cut from the rrn copies of "
              f"{sorted({e[0] for e in extra})}, which have no fallback insert at this region")
    uncut = sorted(set(lacking) - {e[0] for e in extra})
    if uncut:
        print(f"      {r}: no rrn copy of {uncut} yields the {r} insert, so they stay untested here")
unknown = sum(1 for f in order if region.get(f) not in have)
print(f"  fallback screen: {len(order)} queries; "
      f"{len(order)-unknown} carry a region with a fallback file, {unknown} do not and are not screened")
for r, fs in sorted(counts.items()):
    print(f"      {r}: {len(fs)}")
PY

  : > "$pref.matched.tsv"
  for rf in "$pref.byregion"/*.fasta; do
    [ -e "$rf" ] || continue
    local reg; reg=$(basename "$rf" .fasta)
    local ref="$pref.byregion/$reg.db.fa"
    [ -s "$ref" ] || continue
    "$ENVBIN/vsearch" --usearch_global "$rf" --db "$ref" --id "$ARTEFACT_ID" \
        --maxaccepts 0 --maxrejects 0 \
        --userout "$pref.$reg.matched.tsv" --userfields 'query+target+id' \
        --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log"
    cat "$pref.$reg.matched.tsv" >> "$pref.matched.tsv"
  done

  "$ENVBIN/python" - "$infa" "$pref" <<'PY'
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
print(f"  fallback screen: {len(matched)} of the queries match an abstaining name's insert")
PY
}
run_fallback_filter "$FASTA" "$OUTDIR/fallback_all"

# The screen result for every in-family query, read by step 4 and by the fate table below. It is
# written before any exit, so a run in which stage 2 leaves no empty set still screens its
# non-empty compatible sets.
REGION_CUTS="$REPO/outputs/classifier/regions" \
  "$ENVBIN/python" - "$OUTDIR" "${FALLBACK:-}" "${FEATREGION:-}" "${ABSTAINING:-}" "$FASTA" <<'PY'
import collections, csv, os, sys
d, fb_dir, fr_fp, ab_fp, fa_fp = (sys.argv[1:6] + [""] * 5)[:5]
allq = []
for line in open(fa_fp):
    if line.startswith(">"):
        allq.append(line[1:].split()[0].split(";")[0])
fb_all = collections.defaultdict(set)
mp = os.path.join(d, "fallback_all.matched.tsv")
if os.path.exists(mp):
    for line in open(mp):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0]:
            fb_all[p[0].split(";")[0]].add(p[1].split("|")[0].replace("_", " ").strip())
# The names the reference abstains on, from the release ledger, and the ones each region's fallback
# file can test. A query screened at its region and matching none of them still cannot exclude the
# abstaining names that region carries no insert for, so those are listed per query.
abstaining, represented = [], {}
if ab_fp:
    with open(ab_fp, newline="") as fh:
        ledger = list(csv.DictReader(fh))
    abstaining = sorted(r["name"] for r in ledger if r["status"] == "abstained")
    represented = {r["source_accession"]: r["name"] for r in ledger if r["status"] == "represented"}
    if not abstaining:
        sys.exit(f"FATAL: {ab_fp} lists no abstained name; the ledger and the release disagree")
testable = {}
if fb_dir and os.path.isdir(fb_dir):
    for fn in sorted(os.listdir(fb_dir)):
        if fn.endswith(".fasta"):
            names = set()
            for line in open(os.path.join(fb_dir, fn)):
                if line.startswith(">"):
                    names.add(line[1:].split("|")[0].replace("_", " ").strip())
            dbf = os.path.join(d, "fallback_all.byregion", fn[:-6] + ".db.fa")
            if os.path.exists(dbf):
                names |= {l[1:].split("|")[0].replace("_", " ").strip() for l in open(dbf) if l.startswith(">")}
            testable[fn[:-6]] = names
region = {}
if fr_fp and os.path.exists(fr_fp):
    with open(fr_fp, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            region[r["feat_id"]] = r["region"]
# A type strain whose release record does not hold a region's whole insert cannot be excluded there
# either, because step 2 compares a variant with that record. trimragged recorded where it placed each
# record's two primer sites when it cut the classifier's region files from the same records
# (outputs/classifier/regions/<REGION>_{fwd,rev}_stats.tsv). A site it placed by alignment outside the
# record, by the offset in the fifth field, marks a record that begins or ends inside the insert, and a
# site it could not place leaves the record's coverage unknown. Those type strains are listed with the
# abstaining names, at the regions this run's queries carry, joined to the ledger by the record's
# accession. A record whose primer site differs from the primer, or that begins at or inside the
# primer, holds the insert and is not listed, although the release's region file leaves it out.
no_insert = {}
for reg in sorted({region.get(f, "") for f in allq} & set(testable)):
    if not represented:
        break
    lacking = set()
    for side in ("fwd", "rev"):
        fp = os.path.join(os.environ["REGION_CUTS"], f"{reg}_{side}_stats.tsv")
        if not os.path.exists(fp):
            sys.exit(f"FATAL: {fp} is absent. It records where trimragged placed each record's {reg} "
                     f"primer site, which decides the type strains whose record does not span {reg}.")
        seen = set()
        for line in open(fp):
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                sys.exit(f"FATAL: {fp}: a row with fewer than five fields: {line[:80]!r}")
            seen.add(p[0])
            if p[1] == "Unmatched" or (p[1] == "Alignment" and int(p[4]) > 0):
                lacking.add(p[0])
        if seen != set(represented):
            sys.exit(f"FATAL: {fp} holds {len(seen)} records, {len(seen - set(represented))} of them absent "
                     f"from the represented rows of {ab_fp} and {len(set(represented) - seen)} of those "
                     f"missing, so the two are not from one release")
    no_insert[reg] = {represented[a] for a in lacking}
    print(f"  fallback screen: at {reg}, {len(no_insert[reg])} of the {len(represented)} records do not "
          f"span the insert and are listed as untested")
with open(os.path.join(d, "fallback_screen_all.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["feature", "fallback_screen", "fallback_names", "abstaining_untested_at_region"])
    for f in sorted(allq):
        reg = region.get(f, "")
        if not fb_dir:
            screen = "not_applied"
        elif reg not in testable:
            screen = "no_fallback_for_region"
        else:
            screen = "matched" if f in fb_all else "no_match"
        untested = sorted((set(abstaining) - testable.get(reg, set())) | no_insert.get(reg, set())) \
            if abstaining else []
        w.writerow([f, screen, "; ".join(sorted(fb_all.get(f, ()))), "; ".join(untested)])
print(f"  fallback screen: recorded for all {len(allq)} in-family queries")
PY

# write_provenance: this run's record, written on both exits below. Step 4 reads filter_a_chimera
# from it. A count the early exit never reaches is written as 0.
write_provenance() {
{
  printf 'stage\tstage3_novelty_cascade\n'
  printf 'stage2_summary\t%s\n' "$(readlink -f "$STAGE2")"
  printf 'candidates_in\t%s\n' "${N_CAND:-0}"
  printf 'filter_a_chimera\t%s\n' "$FILTER_A"
  printf 'filter_a_chimera_calls\t%s\n' "${CHIMERA_CALLS:-NOT_APPLIED}"
  printf 'filter_a_chimera_removed\t%s\n' "${N_CHIM:-0}"
  printf 'abstaining_ledger\t%s\n' "${ABSTAINING:-NOT_SUPPLIED}"
  printf 'filter_b_cross_study\tsatisfied_upstream_recruitment_arm\n'
  printf 'filter_c_multicopy_reference\t%s\n' "${MULTICOPY:-NOT_APPLIED}"
  printf 'filter_d_conspecific_reference\t%s\n' "${CONSPECIFIC:-NOT_APPLIED}"
  printf 'filter_g_fallback_regions\t%s\n' "${FALLBACK:-NOT_APPLIED}"
  printf 'filter_g_feature_region_map\t%s\n' "${FEATREGION:-NOT_APPLIED}"
  printf 'filter_e_ruleout\tstage2_unassigner_hard_0.975_constant\n'
  printf 'artefact_identity\t%s\n' "$ARTEFACT_ID"
  printf 'cluster_identity\t%s\n' "$CLUSTER_ID"
  printf 'clusters\t%s\n' "${N_CLUST:-0}"
  printf 'survivors_to_clustering\t%s\n' "${N_SURV:-0}"
  printf 'abundance_table\t%s\n' "${ABUNDANCE:-NONE}"
  printf 'vsearch\t%s\n' "$VS_OUT"
  printf 'threads\t%s\n' "$THREADS"
  printf 'host\t%s\n' "$(hostname)"
  # Orientation: stage 3 does not orient, it REQUIRES pre-oriented input and verifies it. Recorded so a
  # later reader can tell an oriented run from an un-oriented one without re-deriving it from the fasta.
  printf 'query_orientation\tvsearch_--orient_upstream_stage2\n'
  printf 'strand_flag\tnot_passed_query_is_pre_oriented\n'
  printf 'candidates_orient_reverse\t%s\n' "${N_NOTFWD:-0}"
  # n_missing is set only where the type-strain identity search ran. Without --typestrains the
  # count is recorded as not_run, so it cannot be read as a search that measured every candidate.
  printf 'type_strain_identity_unmeasured\t%s\n' "${n_missing:-not_run}"
} > "$OUTDIR/stage3.provenance.tsv"
}

if [ "${N_CAND:-0}" -eq 0 ]; then
  echo "  stage3: no empty compatible set; nothing further to screen"
  printf 'feature\tfate\tdetail\tidentity_to_type_strains\tflag\tfallback_screen\tabstaining_untested_at_region\n' \
    > "$OUTDIR/stage3_fate.tsv"
  : > "$OUTDIR/type_strain_identity.tsv"
  # A call table given to this run is recorded as applied, as on the main path, so step 4 run
  # without the same table stops rather than report its calls unscreened.
  if [ -n "${CHIMERA_CALLS:-}" ]; then FILTER_A="applied"; else FILTER_A="not_applied"; fi
  write_provenance
  exit 0
fi

## ------------------------------------------------------------------ filter a: chimera
# The verdicts come from pipeline/chimera_screen.py, which screens every variant of the study in each
# sample with that sample's read counts. A candidate set alone carries neither the parents of its
# chimeras, which are the abundant variants step 2 named, nor their abundances, so a de novo test run
# here could not call a chimera. Filter a therefore reads the per-variant call and runs no search.
: > "$OUTDIR/chimeric.fasta"
if [ -n "$CHIMERA_CALLS" ]; then
  [ -s "$CHIMERA_CALLS" ] || { echo "FATAL: --chimera-calls was supplied but is missing or empty: $CHIMERA_CALLS" >&2; exit 1; }
  "$ENVBIN/python" - "$OUTDIR/candidates.fasta" "$CHIMERA_CALLS" "$OUTDIR" <<'PY'
import csv, sys
cand_fa, calls_fp, d = sys.argv[1:4]
call = {}
with open(calls_fp, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        call[r["feature"]] = r["call"]
seqs, order, name = {}, [], None
for line in open(cand_fa):
    if line.startswith(">"):
        name = line[1:].split()[0].split(";")[0]
        order.append(name); seqs[name] = [line]
    else:
        seqs[name].append(line)
missing = [f for f in order if f not in call]
if missing:
    sys.exit(f"FATAL: {len(missing)} of {len(order)} candidates carry no chimera call, e.g. "
             f"{missing[:3]}. The call table and the candidates are not from one query set.")
bad = {call[f] for f in order} - {"chimeric", "not_chimeric"}
if bad:
    sys.exit(f"FATAL: unrecognised chimera calls {sorted(bad)}")
with open(f"{d}/chimeric.fasta", "w") as c, open(f"{d}/nonchimeric.fasta", "w") as n:
    for f in order:
        (c if call[f] == "chimeric" else n).writelines(seqs[f])
PY
  FILTER_A="applied"
else
  cp "$OUTDIR/candidates.fasta" "$OUTDIR/nonchimeric.fasta"
  FILTER_A="not_applied"
  echo "  filter a (chimera): NOT APPLIED (no --chimera-calls supplied). Empty sets are not screened"
  echo "                      for chimeras, and a chimera reaches step 4 as a candidate."
fi
N_CHIM=$(count_fasta "$OUTDIR/chimeric.fasta")
N_NONCHIM=$(count_fasta "$OUTDIR/nonchimeric.fasta")
echo "  filter a (chimera, $FILTER_A): removed $N_CHIM, retained $N_NONCHIM"
if [ $((N_CHIM + N_NONCHIM)) -ne "$N_CAND" ]; then
  echo "FATAL: chimera filter accounts for $((N_CHIM + N_NONCHIM)) of $N_CAND candidates" >&2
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
  # they do not carry to this one. The type-strain identity search below already
  # runs exhaustively for the same reason.
  "$ENVBIN/vsearch" --usearch_global "$infa" --db "$ref" --id "$ARTEFACT_ID" \
      --maxaccepts 0 --maxrejects 0 \
      --userout "$pref.matched.tsv" --userfields 'query+target+id' \
      --notmatched "$pref.survivors.fasta" --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log"
  # The count is over distinct queries rather than over output rows. Under the exhaustive search
  # above, --userout writes one row per accepted target, so a query matching forty rrn copies
  # contributes forty rows and a line count reports a removal figure several times the number of
  # features withdrawn. The type-strain identity block below reduces per feature for the same reason. The
  # survivor set comes from --notmatched and is already per query, so the reported count was the
  # only figure at risk.
  local m; m=$(cut -f1 "$pref.matched.tsv" | sort -u | wc -l)
  local rows; rows=$(wc -l < "$pref.matched.tsv")
  echo "  filter $label: removed $m feature(s) at >= ${ARTEFACT_ID} identity (from $rows match rows)"
}


# Filter g over the non-chimeric empty sets is the subset of that one search.
"$ENVBIN/python" - "$OUTDIR" <<'PY'
import sys
d = sys.argv[1]
keep, name, seqs = [], None, {}
for line in open(f"{d}/nonchimeric.fasta"):
    if line.startswith(">"):
        name = line[1:].split()[0].split(";")[0]
        keep.append(name); seqs[name] = [line]
    else:
        seqs[name].append(line)
want = set(keep)
rows = []
try:
    for line in open(f"{d}/fallback_all.matched.tsv"):
        p = line.rstrip("\n").split("\t")
        if p and p[0].split(";")[0] in want:
            rows.append(line)
except FileNotFoundError:
    pass
matched = {r.split("\t")[0].split(";")[0] for r in rows}
with open(f"{d}/filter_g.matched.tsv", "w") as fh:
    fh.writelines(rows)
with open(f"{d}/filter_g.survivors.fasta", "w") as fh:
    for f in keep:
        if f not in matched:
            fh.writelines(seqs[f])
print(f"  filter g: returned {len(matched)} empty set(s) to step 4 as a described species the "
      f"reference cannot represent")
PY

run_artefact_filter c "$MULTICOPY"  "$OUTDIR/filter_g.survivors.fasta" "$OUTDIR/filter_c"
run_artefact_filter d "$CONSPECIFIC" "$OUTDIR/filter_c.survivors.fasta" "$OUTDIR/filter_d"

SURVIVORS="$OUTDIR/filter_d.survivors.fasta"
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

## ------------------------------------------------------- type-strain identity and low-identity FLAG (not a filter)
if [ -n "$TYPESTRAINS" ]; then
  [ -s "$TYPESTRAINS" ] || { echo "FATAL: --typestrains missing: $TYPESTRAINS" >&2; exit 1; }
  # --id 0 so every candidate gets its best identity reported, including the distant ones the flag exists
  # to surface. Filtering here would hide exactly the features being looked for.
  "$ENVBIN/vsearch" --usearch_global "$OUTDIR/candidates.fasta" --db "$TYPESTRAINS" \
      --id 0.0 --maxaccepts 0 --maxrejects 0 --top_hits_only \
      --userout "$OUTDIR/type_strain_identity.tsv" --userfields 'query+id' \
      --threads "$THREADS" --quiet 2>>"$OUTDIR/vsearch.log" || true
  # Reduce to the best identity per FEATURE first: --top_hits_only emits one row per tied top hit, so
  # counting rows reports several times the true number of flagged features.
  n_flag=$(awk -F'\t' -v F="$LOW_ID_FLAG" '
      {k=$1; sub(/;.*/,"",k); v=$2+0; if(!(k in best) || v>best[k]) best[k]=v}
      END{n=0; for(k in best) if(best[k]<F) n++; print n+0}' "$OUTDIR/type_strain_identity.tsv" 2>/dev/null || true)
  n_flag=${n_flag:-0}
  echo "  low-identity flag (<${LOW_ID_FLAG}% to type strains): $n_flag candidate(s) flagged for inspection"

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
      "$OUTDIR/candidates.fasta" "$OUTDIR/type_strain_identity.tsv")
  if [ "${n_missing:-0}" -ne 0 ]; then
    echo "FATAL: $n_missing of $N_CAND candidates returned no alignment row in the type-strain identity search." >&2
    echo "       An unmeasured identity must not be emitted as a verdict below the family boundary." >&2
    echo "       Check that the candidates are plus-oriented and that the type-strain identity" >&2
    echo "       search completed." >&2
    exit 1
  fi
  echo "  type-strain identity coverage: all $N_CAND candidates carry a measured identity"
else
  : > "$OUTDIR/type_strain_identity.tsv"
  echo "  low-identity flag: NOT APPLIED (no --typestrains supplied)"
fi

## ------------------------------------------------------------------ per-feature fate
"$ENVBIN/python" - "$OUTDIR" "$LOW_ID_FLAG" "${FALLBACK:-}" "${FEATREGION:-}" "${ABSTAINING:-}" "$FASTA" <<'PY'
import os, sys, csv, collections
d = sys.argv[1]
low_id = float(sys.argv[2]) if len(sys.argv) > 2 else None
fb_dir, fr_fp, ab_fp, fa_fp = (sys.argv[3:7] + ["", "", "", ""])[:4]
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
scr = {}
with open(os.path.join(d, "fallback_screen_all.tsv"), newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        scr[r["feature"]] = (r["fallback_screen"], r["abstaining_untested_at_region"])
missing = sorted(cand - set(scr))
if missing:
    sys.exit(f"FATAL: {len(missing)} candidates carry no fallback screen row, e.g. {missing[:3]}")
mc   = pairs(os.path.join(d, "filter_c.matched.tsv"))
cons = pairs(os.path.join(d, "filter_d.matched.tsv"))
# Filter g. The detail is the fallback header, whose first '|'-delimited field is the species,
# so a rescued feature names the described species it was withdrawn to, not merely a fate.
fallb = pairs(os.path.join(d, "filter_g.matched.tsv"))
best_id = {}
fid = os.path.join(d, "type_strain_identity.tsv")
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
    if f in chim:   fate, detail = "removed_chimera", "uchime_denovo_per_sample_majority"
    elif f in fallb:fate, detail = "removed_unrepresented_species", fallb[f]
    elif f in mc:   fate, detail = "removed_multicopy_rrn", mc[f]
    elif f in cons: fate, detail = "removed_conspecific", cons[f]
    elif f in clust:fate, detail = "candidate_clustered", f"cluster_{clust[f]}"
    else:           fate, detail = "candidate_unclustered", ""
    ident = best_id.get(f)
    # The flag marks a candidate as possibly not Lactobacillaceae at all. It never changes the fate.
    flag = "" if ident is None or low_id is None else ("flag_low_identity" if ident < low_id else "")
    screen, untested = scr[f]
    rows.append((f, fate, detail, "" if ident is None else f"{ident:.1f}", flag, screen, untested))
with open(os.path.join(d, "stage3_fate.tsv"), "w", newline="") as fh:
    # lineterminator is explicit: csv.writer defaults to CRLF, which leaves a bare CR as the last
    # field for any shell consumer and makes an empty trailing column read as non-empty.
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["feature", "fate", "detail", "identity_to_type_strains", "flag",
                "fallback_screen", "abstaining_untested_at_region"])
    w.writerows(rows)
n_flag = sum(1 for r in rows if r[4])
if n_flag:
    print(f"    flagged for low identity to type strains (reported, NOT removed): {n_flag}")
if len(rows) != len(cand):
    sys.exit(f"FATAL: fate table has {len(rows)} rows for {len(cand)} candidates")
from collections import Counter
for k, v in sorted(Counter(r[1] for r in rows).items()):
    print(f"    {k}: {v}")
print(f"  stage3: fate recorded for all {len(rows)} candidates")
PY

## ------------------------------------------------------------------ provenance
write_provenance

echo "  stage3: wrote $OUTDIR/stage3_fate.tsv"
