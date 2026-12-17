#!/usr/bin/env python3
"""One consolidated supplementary comparison table, every number re-scored from raw per-query output
with a SINGLE consistent category definition. Nothing is stitched from a pre-scored summary.

Why re-score rather than merge summaries: the three prior scorers disagreed on one thing -- the LTP
false-novelty scorer folded "ambiguous set that contains the truth" into `correct` (3 categories),
while b4_score.py kept `ambiguous` separate (4 categories). One comparison table needs one scheme.
The 4-category scheme is applied on both axes, being the more granular one and covering every query:

    correct1   : compatible set == {one own species}         (resolved, right)
    wrong1     : compatible set == {one other species}       (resolved, wrong = misassignment)
    ambiguous  : |compatible set| >= 2                        (could not resolve to one)
    none       : compatible set is empty                      (novel on false-novelty; no call on resolution)

plus expected_in_set = the count where an own species is anywhere in the set (any size), for context.
A query's own species is the expected species below, and on the falsenovelty axis also every other
species whose type genome lies within 95% ANI of its assembly.

Compatible set per method, from raw:
  UNASSIGNER : per-query rows of unassigner_output.tsv; a species is compatible iff
               probability_incompatible < 0.5 (Tanes 2024 p.5). All-"NA" query -> empty set.
  DADA2      : assignSpecies "matched" field -- "Genus sp1/sp2" -> {Genus sp1, Genus sp2}; "" -> empty.
  IDTAXA     : IdTaxa species call -- one binomial or "" -> set of size 1 or 0.

EXPECTED (ground truth):
  resolution   : accession -> canonical binomial (canonical_species.tsv)
  falsenovelty : the non-type conspecific benchmark (validation/conspecific_benchmark.tsv, written by
                 build_conspecifics.py --benchmark). A query is scored only if its row reads
                 benchmark=yes, and its expected species is that of the type genome closest to it by
                 ANI, through canonical_label_map.tsv. A query from a type-material or quarantined
                 assembly, or one the table does not hold, is left out of every method's denominator
                 alike, whatever label the method's own output file carries. The query's own species
                 are every species whose type genome lies within 95% ANI of its assembly (the table's
                 species_within_95), so a set of exactly one of them is correct1, and
                 expected_in_set counts a set holding any of them. score_cell(..., closest_only=True)
                 takes the closest type genome's species alone, for the sensitivity analysis.

    python3 unified_score.py [--out <table>]     (default: outputs/classifier/supplementary_comparison.tsv)

Nomenclature reconciliation (LTP carries 3-year-old names): every called name is first read as the
correct name the release's synonyms table gives it, where it is a homotypic or heterotypic synonym in
the snapshot, and then folded to species rank. A call counts as hitting the expected species if the
binomials agree, OR the epithet agrees and the epithet is not shared across genera in the roster
(the genus-transfer case, e.g. Lactobacillus->Lacticaseibacillus).
"""
import collections
import csv
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths  # noqa: E402
from species_rank import species_rank as collapse, epithet  # noqa: E402

CUTOFF = 0.5
HOME = os.path.expanduser("~")
CL = paths.CLASSIFIER_OUT                # resolved from this repository, not from a home directory
LEVELS = ["full_length", "V1-V2", "V1-V3", "V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V6"]

# Every input main() and the module-level tables below read, named before any is read. A clone holds
# the roster, the synonym table and the benchmark; the others are the scoring campaigns' outputs,
# held outside the repository, and tables earlier steps write. A script importing this module checks
# the inputs it needs itself, as sensitivity_ani_bound.py does.
REQUIRED = [
    (f"{CL}/canonical_species.tsv", None, "the canonical species roster"),
    (f"{CL}/canonical_label_map.tsv", None, "the label map workflow/build_canonical_species.py writes"),
    (os.path.join(paths.DB_OUTPUT_ROOT, "tables", "synonyms.csv"), None, "the release's synonym table"),
    (f"{CL}/validation/conspecific_benchmark.tsv", None, "the conspecific benchmark"),
    (paths.MATRIX_OUT, "LTDB_MATRIX_OUT", "the per-query outputs of the LactoTypeDB scoring campaign"),
    (paths.LTP_RAW, "LTDB_LTP_RAW", "the per-query outputs of the Living Tree Project scoring campaign"),
    (f"{CL}/b3/dada2/dada2_raw.tsv", None, "the DADA2 calls against LactoTypeDB, from workflow/b3_dada2.R"),
    (f"{CL}/method_matrix/dada2_ltp_raw.tsv", None,
     "the DADA2 calls against LTP 08_2023, from workflow/method_ltp_dada2.R"),
    (f"{CL}/b3/idtaxa/idtaxa_raw.tsv", None, "the IDTAXA calls against LactoTypeDB, from workflow/b3_idtaxa.R"),
    (f"{CL}/method_matrix/idtaxa_stock_ltp_raw.tsv", None,
     "the IDTAXA calls against LTP 08_2023, from workflow/method_ltp_idtaxa.R"),
    (f"{CL}/method_matrix/idtaxa_sub_ltp_raw.tsv", None,
     "the IDTAXA calls against LTP 08_2023 with LactoTypeDB substituted, from workflow/method_ltp_idtaxa.R"),
]
if __name__ == "__main__":
    paths.require_inputs(REQUIRED)


# collapse (species-rank fold) and epithet are imported from species_rank: one shared definition
# with classify.py and score_matrix.py so the species-rank fold cannot diverge.


def load_tsv_map(fp, k, v):
    with open(fp) as f:
        return {r[k]: r[v] for r in csv.DictReader(f, delimiter="\t")}


ACC2SP = load_tsv_map(f"{CL}/canonical_species.tsv", "accession", "species_binomial")
LAB2SP = load_tsv_map(f"{CL}/canonical_label_map.tsv", "raw_label", "species_binomial")
OURS = {collapse(v) for v in ACC2SP.values()}
_byep = collections.defaultdict(set)
for b in OURS:
    _byep[epithet(b)].add(collapse(b).split()[0])
HOMONYMS = {e for e, g in _byep.items() if len(g) > 1}

# Synonym name -> correct name, for the synonyms whose correct name is in scope, from the release's
# synonyms table. LTP 08_2023 files some species under names the snapshot treats as synonyms, for
# example Companilactobacillus salsicarnum for C. mishanensis.
with open(os.path.join(paths.DB_OUTPUT_ROOT, "tables", "synonyms.csv"), newline="") as _f:
    SYN2CORRECT = {r["syn_name"]: r["correct_name"] for r in csv.DictReader(_f)
                   if r["relation"] in ("homotypic", "heterotypic")}


def species_of(name):
    """The species, at species rank and under the snapshot's names, that a called name denotes."""
    s = collapse(SYN2CORRECT.get(name, name))
    return collapse(SYN2CORRECT.get(s, s))


def hits(called, expected):
    c, e = collapse(called), collapse(expected)
    if c == e:
        return True
    ce, ee = epithet(called), epithet(expected)
    return bool(ce) and ce == ee and ee not in HOMONYMS


def parse_fasta_headers(fp):
    ids = {}
    with open(fp, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                d = line[1:].rstrip("\n")
                parts = re.split(r"[ \t]", d, 1)
                ids[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
    return ids


# conspecific query_id -> canonical binomial of its closest type genome, and -> the canonical binomials
# of every species whose type genome lies within 95% ANI of its assembly, for the benchmark's queries only
BENCHMARK, WITHIN_95 = {}, {}
with open(f"{CL}/validation/conspecific_benchmark.tsv", newline="") as _f:
    for _r in csv.DictReader(_f, delimiter="\t"):
        if _r["benchmark"] == "yes":
            BENCHMARK[_r["seqid"]] = LAB2SP.get(_r["closest_species"]) or collapse(_r["closest_species"])
            WITHIN_95[_r["seqid"]] = {LAB2SP.get(s) or collapse(s) for s in _r["species_within_95"].split(";") if s}
if not BENCHMARK:
    sys.exit("FATAL: conspecific_benchmark.tsv marks no query benchmark=yes")
_outside = [q for q in BENCHMARK if BENCHMARK[q] not in WITHIN_95[q]]
if _outside:
    sys.exit(f"FATAL: {len(_outside)} benchmark rows whose closest species is not among species_within_95, "
             f"for example {_outside[0]}")


def expected_for(axis, qid, label=None, given=None):
    if axis == "falsenovelty":
        return BENCHMARK.get(qid.split()[0])
    if given:
        return given
    if axis == "resolution":
        return ACC2SP.get(qid)
    if label:
        return LAB2SP.get(label) or collapse(label)
    return None


def score_cell(rows_qid_to_set, axis, closest_only=False, within=None):
    """rows_qid_to_set: {qid: (expected, compatible_set)}. Returns the 4 counts + expected_in_set.
    On the falsenovelty axis a query's own species are those `within` maps it to, WITHIN_95 unless
    the caller passes the map of its own sequences, or with closest_only the expected species alone."""
    within = WITHIN_95 if within is None else within
    c = collections.Counter()
    ein = 0
    for qid, (exp, mset) in rows_qid_to_set.items():
        # Count at species rank under the snapshot's names: each called name is read through the
        # synonyms table, and two subspecies of one species are one compatible species to 16S, so the
        # singleton ("resolved") test folds both first. The fold changes only Unassigner cells, whose
        # sets carry subspecies; the synonym reading changes the cells of references with older names.
        cset = {species_of(m) for m in mset}
        own = {exp} if axis != "falsenovelty" or closest_only else within.get(qid.split()[0], {exp})
        in_set = any(hits(m, e) for m in cset for e in own)
        if in_set:
            ein += 1
        if len(cset) == 0:
            c["none"] += 1
        elif len(cset) == 1:
            c["correct1" if in_set else "wrong1"] += 1
        else:
            c["ambiguous"] += 1
    n = sum(c.values())
    return c, n, ein


# ---- readers: each yields (method, reference, config, region, axis, {qid:(expected,set)}) ----------

def dada2_set(matched):
    matched = (matched or "").strip()
    if not matched:
        return set()
    t = matched.split()
    return {f"{t[0]} {s}" for s in " ".join(t[1:]).split("/") if s}


def read_dada2(fp, reference, source):
    with open(fp) as f:
        rd = list(csv.DictReader(f, delimiter="\t"))
    cells = collections.defaultdict(dict)
    for r in rd:
        region = r.get("level") or r.get("region")
        axis = r["axis"]
        exp = expected_for(axis, r["query_id"], label=r.get("label"), given=r.get("expected"))
        if not exp:
            continue
        cells[(region, axis)][r["query_id"]] = (exp, dada2_set(r.get("matched")))
    for (region, axis), d in cells.items():
        yield ("DADA2", reference, "assignSpecies allowMultiple=TRUE tryRC=FALSE", region, axis, d, source)


def read_idtaxa(fp, reference, config, source):
    with open(fp) as f:
        rd = list(csv.DictReader(f, delimiter="\t"))
    cells = collections.defaultdict(dict)
    for r in rd:
        region = r.get("level") or r.get("region")
        axis = r["axis"]
        exp = expected_for(axis, r["query_id"], given=r.get("expected"))
        if not exp:
            continue
        m = (r.get("matched") or "").strip()
        cells[(region, axis)][r["query_id"]] = (exp, {m} if m else set())
    for (region, axis), d in cells.items():
        yield ("IDTAXA", reference, config, region, axis, d, source)


def read_unassigner_cell(fp, axis):
    """One unassigner_output.tsv -> {qid: compatible_set}. species with prob_incompatible < 0.5."""
    q2set = collections.defaultdict(set)
    q2seen = set()
    with open(fp) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qid = r["query_id"]; q2seen.add(qid)
            sp = r.get("species")
            pr = r.get("probability_incompatible")
            if sp in (None, "NA") or pr in (None, "NA"):
                continue
            try:
                if float(pr) < CUTOFF:
                    q2set[qid].add(sp)
            except ValueError:
                continue
    return {q: q2set.get(q, set()) for q in q2seen}


def read_unassigner_460(source):
    for cfg in ("hard", "soft"):
        for axis in ("resolution", "falsenovelty"):
            for lv in LEVELS:
                fp = f"{paths.MATRIX_OUT}/{cfg}/{axis}/{lv}/out/unassigner_output.tsv"
                if not os.path.exists(fp):
                    continue
                raw = read_unassigner_cell(fp, axis)
                d = {}
                for qid, mset in raw.items():
                    exp = expected_for(axis, qid)
                    if exp:
                        d[qid] = (exp, mset)
                cfgname = f"{'hard 0.975' if cfg=='hard' else 'soft 0.991'} constant-rate"
                yield ("UNASSIGNER", "LactoTypeDB-460", cfgname, lv, axis, d, f"{source}/{cfg}")


def read_unassigner_ltp(source):
    # (threshold_label, resolution_dir, falsenovelty_dir). Both hard 0.975 and soft 0.991 are Tanes
    # 2024 p.5 documented defaults; the directory records the threshold, the cell name records the
    # rate. The variable-rate estimator is not read. It changes no misassignment call on this
    # family, and its only faithful training pool, Greengenes, is outdated. Only rate=="constant"
    # cells are read.
    for thr, res_dir, fn_dir in (("hard 0.975", "matrix", "matrix_fn"),
                                 ("soft 0.991", "matrix_soft", "matrix_fn_soft")):
        for axkind, sub in (("resolution", res_dir), ("falsenovelty", fn_dir)):
            for cell in sorted(glob.glob(f"{paths.LTP_RAW}/{sub}/*__*__*")):
                fp = f"{cell}/unassigner_output.tsv"
                if not os.path.exists(fp):
                    continue
                base = os.path.basename(cell)
                ref, rate, region = base.split("__")
                if rate != "constant":
                    continue
                raw = read_unassigner_cell(fp, axkind)
                d = {}
                for qid, mset in raw.items():
                    exp = expected_for(axkind, qid)
                    if exp:
                        d[qid] = (exp, mset)
                refdb = "LTP+_02_2026" if ref.startswith("ltplus") else "LTP_08_2023"
                variant = "our460-substituted" if ref.endswith("_sub") else "stock"
                cfg = f"{thr} constant-rate"
                yield ("UNASSIGNER", f"{refdb} ({variant})", cfg, region, axkind, d,
                       f"{source}/{sub}/{base}")


def main(out=None):
    sources = []
    # Unassigner (both references)
    sources += list(read_unassigner_460(os.path.basename(paths.MATRIX_OUT)))
    sources += list(read_unassigner_ltp(os.path.basename(paths.LTP_RAW)))
    # DADA2
    sources += list(read_dada2(f"{CL}/b3/dada2/dada2_raw.tsv", "LactoTypeDB-460", "b3/dada2"))
    # DADA2 LTP raw has a 'reference' column (ltp_stock/ltp_sub) -> split per reference
    with open(f"{CL}/method_matrix/dada2_ltp_raw.tsv") as f:
        drows = list(csv.DictReader(f, delimiter="\t"))
    for refval in ("ltp_stock", "ltp_sub"):
        cells = collections.defaultdict(dict)
        for r in drows:
            if r["reference"] != refval:
                continue
            axis = r["axis"]; region = r["level"]
            exp = expected_for(axis, r["query_id"], label=r.get("label"))
            if exp:
                cells[(region, axis)][r["query_id"]] = (exp, dada2_set(r.get("matched")))
        variant = "our460-substituted" if refval == "ltp_sub" else "stock"
        for (region, axis), d in cells.items():
            sources.append(("DADA2", f"LTP_08_2023 ({variant})",
                            "assignSpecies allowMultiple=TRUE tryRC=FALSE", region, axis, d,
                            "method_matrix/dada2_ltp"))
    # IDTAXA small-DB (the 460, family-only training)
    sources += list(read_idtaxa(f"{CL}/b3/idtaxa/idtaxa_raw.tsv", "LactoTypeDB-460",
                                "IdTaxa thr=60 (460 family-only training)", "b3/idtaxa"))
    # IDTAXA comprehensive-DB (LTP all-bacteria training), per reference file
    for refval, fp in [("stock", f"{CL}/method_matrix/idtaxa_stock_ltp_raw.tsv"),
                       ("our460-substituted", f"{CL}/method_matrix/idtaxa_sub_ltp_raw.tsv")]:
        for tup in read_idtaxa(fp, f"LTP_08_2023 ({refval})",
                               "IdTaxa thr=60 (LTP all-bacteria training)", "method_matrix/idtaxa_ltp"):
            sources.append(tup)

    out_rows = []
    for method, reference, config, region, axis, d, source in sources:
        if not d:
            continue
        c, n, ein = score_cell(d, axis)
        out_rows.append(dict(
            method=method, reference=reference, config=config, region=region, axis=axis, n=n,
            correct1=c["correct1"], wrong1=c["wrong1"], ambiguous=c["ambiguous"], none=c["none"],
            expected_in_set=ein,
            pct_correct1=round(100 * c["correct1"] / n, 2) if n else 0,
            pct_wrong1=round(100 * c["wrong1"] / n, 2) if n else 0,
            pct_expected_in_set=round(100 * ein / n, 2) if n else 0,
            source=source))
        if c["correct1"] + c["wrong1"] + c["ambiguous"] + c["none"] != n:
            sys.exit(f"FAIL: {method}/{reference}/{region}/{axis} categories do not sum to n")

    out_rows.sort(key=lambda r: (r["axis"], r["method"], r["reference"], r["config"],
                                 LEVELS.index(r["region"]) if r["region"] in LEVELS else 99))
    out = out or f"{CL}/supplementary_comparison.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    print(f"wrote {out}  ({len(out_rows)} cells)")

    # coverage report
    combos = collections.Counter((r["method"], r["reference"], r["config"], r["axis"]) for r in out_rows)
    print(f"\ndistinct (method, reference, config, axis) blocks: {len(combos)}")
    for k in sorted(combos):
        print(f"  {k[0]:10s} {k[1]:34s} {k[2]:42s} {k[3]:12s} regions={combos[k]}")
    return 0


if __name__ == "__main__":
    import argparse
    _ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    _ap.add_argument("--out", default=None, help="write the table here instead of outputs/classifier/")
    sys.exit(main(_ap.parse_args().out))
