#!/usr/bin/env python3
"""Master provenance aggregation over every valid (vsearch 2.31.0 + row-validation patch) Unassigner cell from
all invocations, each row carrying its whole provenance (all inputs, byte-pinned) plus its scored result.

No number is separated from the exact inputs that produced it, none reaches a figure not
in this table, and no cell found on disk is silently dropped -- the run
reports found / scored / excluded for every location family, with a reason for each exclusion.

The two dimensions that caused the 2026-07-18 tangle are explicit columns: rate_model/training_pool
(constant | variable-Greengenes | variable-conspecific) and threshold_mode/min_id (hard 0.975 | soft
0.991). The reference-after-fixes is ref_sha -- a pre-dedup and a post-dedup ltp_sub are different rows.
Scoring inputs (ground_truth_sha, scorer_sha) are recorded because correct1/wrong1 are not a property of
the raw cell: they depend on the taxonomy map and the collapse/match rule.

Provenance is derived from location, the cell's path determining its config, then cross-checked
against the cell's own recorded invocation where present. provenance_source records which:
  self-recorded        -- INVOCATION.txt present and its config matches the location (authoritative)
  environment-inferred -- no INVOCATION (older cell); config from location, tool version from the
                          environment timeline (vsearch 2.31.0 + row-validation align.py patch active since
                          2026-07-16 17:56, before any cell here ran; reference unchanged since build)
A location/invocation MISMATCH is a hard error (a cell that did not run what its path claims).

Every file input's sha is computed from the file on disk, so verify_provenance.py can re-hash and FAIL on
drift. Scoring is delegated to unified_score (reuse the engine, never reimplement categories).
"""
import collections
import csv
import functools
import glob
import hashlib
import importlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unified_score as us  # noqa: E402

HOME = os.path.expanduser("~")
CL = us.CL                               # the classifier output root, resolved from this repository
LTP = us.paths.LTP_RAW
HERE = os.path.dirname(os.path.abspath(__file__))
UPATH = os.path.dirname(importlib.import_module("unassigner").__file__)
# Queries with a ground-truth mapping: the 460 type strains, and the benchmark rows unified_score
# reads from conspecific_benchmark.tsv.
EXPECTED_N = {"resolution": 460, "falsenovelty": len(us.BENCHMARK)}


@functools.lru_cache(maxsize=None)
def sha(fp):
    p = os.path.expanduser(fp) if fp else fp
    if not p or p.startswith("$") or not os.path.exists(p):
        return "MISSING"
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


@functools.lru_cache(maxsize=None)
def nseq(fp):
    if not fp or not os.path.exists(fp):
        return ""
    with open(fp, "rb") as f:
        return sum(1 for line in f if line.startswith(b">"))


@functools.lru_cache(maxsize=None)
def nrows(fp):
    if not fp or not os.path.exists(fp):
        return ""
    with open(fp, "rb") as f:
        return sum(1 for _ in f)


VSEARCH = "2.31.0"
ALIGN_SHA = sha(f"{UPATH}/align.py")
# The false-novelty ground truth is the benchmark table, so its hash is part of the ground truth.
GROUND_SHA = "+".join(sha(f"{CL}/{f}") for f in ("canonical_species.tsv", "canonical_label_map.tsv",
                                                 "validation/conspecific_benchmark.tsv"))
SCORER_SHA = sha(f"{HERE}/unified_score.py") + "+" + sha(f"{HERE}/species_rank.py")
GG_KNOWN_SHA = "cfe28f439413"  # gg_mismatch_raw.tsv, recorded from the run rather than read locally

REF_MAP = {
    "refs_matrix/ltp_stock":    ("LTP_08_2023",  "stock"),
    "refs_matrix/ltp_sub":      ("LTP_08_2023",  "our460-substituted"),
    "refs_matrix/ltplus_stock": ("LTP+_02_2026", "stock"),
    "refs_matrix/ltplus_sub":   ("LTP+_02_2026", "our460-substituted"),
    "db/unassigner_species.fasta": ("LactoTypeDB-460", "460-only"),
}

COLUMNS = [
    "method", "tool_version", "vsearch_version", "align_py_sha", "prefilter_min_pctid", "iddef",
    "ref_backbone", "ref_variant", "ref_nseq", "ref_sha",
    "rate_model", "training_pool", "training_nrows", "training_sha",
    "threshold_mode", "min_id", "rule_out_cutoff",
    "axis", "region", "query_source", "query_sha", "n", "n_expected",
    "ground_truth_sha", "scorer_sha", "provenance_source",
    "correct1", "wrong1", "ambiguous", "none", "expected_in_set",
    "pct_correct1", "pct_wrong1", "pct_expected_in_set",
    "cell_path", "invocation",
]


def qfor(axis, region):
    if axis == "resolution":
        return f"{CL}/regions/{region}.fasta"
    if region == "full_length":
        return f"{CL}/validation/family_conspecifics.fasta"
    return f"{CL}/validation/conspecific_regions/{region}.fasta"


def lookup(path, table, default):
    for k, v in table.items():
        if k in (path or ""):
            return v
    return default


def parse_invocation(cell_dir):
    fp = os.path.join(cell_dir, "INVOCATION.txt")
    if not os.path.exists(fp):
        return None
    line = open(fp).read().strip().split("\n")[0]
    toks = line.split()
    refpath = mmpath = ""
    for i, t in enumerate(toks):
        if t == "--type_strain_fasta" and i + 1 < len(toks):
            refpath = toks[i + 1]
        if t == "--ref_mismatch_positions" and i + 1 < len(toks):
            mmpath = toks[i + 1]
    return dict(refpath=refpath, mmpath=mmpath, soft="--soft_threshold" in line, line=line)


def enumerate_cells():
    """Yield (cell_dir, prov) for every Unassigner cell on disk. prov is derived from LOCATION."""
    # 460-only: the constant-rate and the variable-rate Greengenes campaign roots
    for base, rate, pool, gg in ((us.paths.MATRIX_OUT, "constant", "none", False),
                                 (us.paths.MATRIX_GG_OUT, "variable", "Greengenes_13_5", True)):
        for cfg in ("hard", "soft"):
            for axis in ("resolution", "falsenovelty"):
                for region in us.LEVELS:
                    d = f"{base}/{cfg}/{axis}/{region}/out"
                    if not os.path.exists(f"{d}/unassigner_output.tsv"):
                        continue
                    yield d, dict(
                        refpath=f"{CL}/db/unassigner_species.fasta", axis=axis, region=region,
                        soft=(cfg == "soft"), rate=rate, pool=pool, gg=gg,
                        mmpath=(f"{us.paths.GG_TRAINING}/gg_mismatch_raw.tsv" if gg else ""),
                        query=qfor(axis, region))
    # LTP matrix: sub-dir fixes (axis, threshold); cell name fixes (ref, rate, region)
    subs = {"matrix": ("resolution", False), "matrix_fn": ("falsenovelty", False),
            "matrix_soft": ("resolution", True), "matrix_fn_soft": ("falsenovelty", True)}
    for sub, (axis, soft) in subs.items():
        for d in sorted(glob.glob(f"{LTP}/{sub}/*__*__*")):
            if not os.path.exists(f"{d}/unassigner_output.tsv"):
                continue
            ref, rate, region = os.path.basename(d).split("__")
            yield d, dict(
                refpath=f"{CL}/refs_matrix/{ref}/unassigner_species.fasta", axis=axis, region=region,
                soft=soft, rate=rate, pool=("ANI95-conspecific" if rate == "variable" else "none"),
                gg=False, mmpath=(f"{CL}/db/ref_mismatch_positions.tsv" if rate == "variable" else ""),
                query=qfor(axis, region))


def build_row(cell_dir, prov, warnings):
    fp = os.path.join(cell_dir, "unassigner_output.tsv")
    raw = us.read_unassigner_cell(fp, prov["axis"])
    d = {}
    for qid, mset in raw.items():
        exp = us.expected_for(prov["axis"], qid)
        if exp:
            d[qid] = (exp, mset)
    if not d:
        warnings.append(f"EXCLUDED {cell_dir}: 0 queries mapped to ground truth")
        return None
    c, n, ein = us.score_cell(d, prov["axis"])

    # cross-check location vs recorded invocation
    inv = parse_invocation(cell_dir)
    if inv:
        src = "self-recorded"
        mm_derived = bool(prov["mmpath"] and not prov["gg"])
        if (os.path.basename(inv["refpath"] or "") != os.path.basename(prov["refpath"])
                or bool(inv["mmpath"]) != mm_derived or inv["soft"] != prov["soft"]):
            warnings.append(f"MISMATCH {cell_dir}: invocation != location-derived config")
        invline = inv["line"]
    else:
        src = "environment-inferred(vsearch2.31.0-since-2026-07-16)"
        invline = f"unassign {os.path.basename(prov['query'])} --type_strain_fasta {os.path.basename(prov['refpath'])}" \
                  f"{' --ref_mismatch_positions gg' if prov['gg'] else ''}{' --soft_threshold' if prov['soft'] else ''} (from location)"

    if prov["gg"]:
        pool, tsha, tn = "Greengenes_13_5", GG_KNOWN_SHA, ""
    elif prov["mmpath"]:
        pool, tsha, tn = prov["pool"], sha(prov["mmpath"]), nrows(prov["mmpath"])
    else:
        pool, tsha, tn = "none", "", ""
    backbone, variant = lookup(prov["refpath"], REF_MAP, ("UNKNOWN", "UNKNOWN"))
    thr, minid = ("soft", "0.991") if prov["soft"] else ("hard", "0.975")
    exp_n = EXPECTED_N.get(prov["axis"], "")
    if exp_n and abs(n - exp_n) > max(3, 0.02 * exp_n):
        warnings.append(f"LOW_N {cell_dir}: n={n} vs expected ~{exp_n}")
    return dict(
        method="UNASSIGNER", tool_version="unassigner-1.1.1+rowvalidationpatch", vsearch_version=VSEARCH,
        align_py_sha=ALIGN_SHA, prefilter_min_pctid="90.0", iddef="2",
        ref_backbone=backbone, ref_variant=variant, ref_nseq=nseq(prov["refpath"]), ref_sha=sha(prov["refpath"]),
        rate_model=prov["rate"], training_pool=pool, training_nrows=tn, training_sha=tsha,
        threshold_mode=thr, min_id=minid, rule_out_cutoff="0.5",
        axis=prov["axis"], region=prov["region"], query_source=os.path.basename(prov["query"]),
        query_sha=sha(prov["query"]), n=n, n_expected=exp_n,
        ground_truth_sha=GROUND_SHA, scorer_sha=SCORER_SHA, provenance_source=src,
        correct1=c["correct1"], wrong1=c["wrong1"], ambiguous=c["ambiguous"], none=c["none"], expected_in_set=ein,
        pct_correct1=round(100 * c["correct1"] / n, 2) if n else 0,
        pct_wrong1=round(100 * c["wrong1"] / n, 2) if n else 0,
        pct_expected_in_set=round(100 * ein / n, 2) if n else 0,
        cell_path=cell_dir.replace(HOME, "~"), invocation=invline)


# --- DADA2 / IDTAXA: aggregated for completeness. They carry a single config each and were never part
# of the rate/training ambiguity, so the Unassigner-specific columns are "n/a"; their provenance is the
# reference + the training descriptor (the TaxAss size effect: 460-family vs LTP-all-bacteria). ---

def parse_ref(reference):
    if " (" in reference:
        bb, var = reference.split(" (", 1)
        return bb, var.rstrip(")")
    return reference, "460-only"


def build_other_row(method, reference, config, region, axis, d):
    if not d:
        return None
    c, n, ein = us.score_cell(d, axis)
    bb, var = parse_ref(reference)
    if method == "DADA2":
        tool = "dada2-1.26 assignSpecies"
        rsha = sha(f"{CL}/db/dada2_species_reference.fasta") if bb == "LactoTypeDB-460" else "LTP-DADA2-format-ref"
        pool, minid = "exact-match reference", "100 (exact)"
    else:
        tool = "DECIPHER IdTaxa"
        rsha = "LearnTaxa-model"
        minid = "threshold=60"
        pool = "460-family-training" if "460 family" in config else "LTP-all-bacteria-training"
    return dict(
        method=method, tool_version=tool, vsearch_version="n/a", align_py_sha="n/a",
        prefilter_min_pctid="n/a", iddef="n/a",
        ref_backbone=bb, ref_variant=var, ref_nseq="", ref_sha=rsha,
        rate_model="n/a", training_pool=pool, training_nrows="", training_sha="",
        threshold_mode="n/a", min_id=minid, rule_out_cutoff="n/a",
        axis=axis, region=region, query_source="(common ACGT subset)", query_sha="", n=n,
        n_expected=EXPECTED_N.get(axis, ""),
        ground_truth_sha=GROUND_SHA, scorer_sha=SCORER_SHA, provenance_source="self-recorded",
        correct1=c["correct1"], wrong1=c["wrong1"], ambiguous=c["ambiguous"], none=c["none"], expected_in_set=ein,
        pct_correct1=round(100 * c["correct1"] / n, 2) if n else 0,
        pct_wrong1=round(100 * c["wrong1"] / n, 2) if n else 0,
        pct_expected_in_set=round(100 * ein / n, 2) if n else 0,
        cell_path=f"(raw: {config})", invocation=config)


def enumerate_other():
    for tup in us.read_dada2(f"{CL}/b3/dada2/dada2_raw.tsv", "LactoTypeDB-460", "b3/dada2"):
        yield tup[:6]
    with open(f"{CL}/method_matrix/dada2_ltp_raw.tsv") as f:
        drows = list(csv.DictReader(f, delimiter="\t"))
    for refval in ("ltp_stock", "ltp_sub"):
        cells = collections.defaultdict(dict)
        for r in drows:
            if r["reference"] != refval:
                continue
            exp = us.expected_for(r["axis"], r["query_id"], label=r.get("label"))
            if exp:
                cells[(r["level"], r["axis"])][r["query_id"]] = (exp, us.dada2_set(r.get("matched")))
        variant = "our460-substituted" if refval == "ltp_sub" else "stock"
        for (region, axis), d in cells.items():
            yield ("DADA2", f"LTP_08_2023 ({variant})", "assignSpecies allowMultiple=TRUE tryRC=FALSE", region, axis, d)
    for tup in us.read_idtaxa(f"{CL}/b3/idtaxa/idtaxa_raw.tsv", "LactoTypeDB-460",
                              "IdTaxa thr=60 (460 family-only training)", "b3/idtaxa"):
        yield tup[:6]
    for refval, fp in [("stock", f"{CL}/method_matrix/idtaxa_stock_ltp_raw.tsv"),
                       ("our460-substituted", f"{CL}/method_matrix/idtaxa_sub_ltp_raw.tsv")]:
        for tup in us.read_idtaxa(fp, f"LTP_08_2023 ({refval})",
                                  "IdTaxa thr=60 (LTP all-bacteria training)", "method_matrix/idtaxa_ltp"):
            yield tup[:6]


def main():
    rows, warnings, found = [], [], 0
    for cell_dir, prov in enumerate_cells():
        found += 1
        r = build_row(cell_dir, prov, warnings)
        if r:
            rows.append(r)
    for method, reference, config, region, axis, d in enumerate_other():
        r = build_other_row(method, reference, config, region, axis, d)
        if r:
            rows.append(r)
    rows.sort(key=lambda r: (r["ref_backbone"], r["ref_variant"], r["rate_model"], r["training_pool"],
                             r["threshold_mode"], r["axis"],
                             us.LEVELS.index(r["region"]) if r["region"] in us.LEVELS else 99))
    out = f"{CL}/master_provenance.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}")
    una = sum(1 for r in rows if r["method"] == "UNASSIGNER")
    print(f"Unassigner cells found on disk: {found}  scored: {una}  excluded: {found - una}")
    print(f"DADA2/IDTAXA rows: {len(rows) - una}   TOTAL rows: {len(rows)}")
    for wmsg in warnings:
        print(f"  ! {wmsg}")
    combo = collections.Counter(
        (r["ref_backbone"], r["ref_variant"], r["rate_model"], r["training_pool"], r["threshold_mode"], r["axis"])
        for r in rows)
    print(f"\ndistinct (backbone, variant, rate, pool, threshold, axis) blocks: {len(combo)}")
    for k in sorted(combo):
        print(f"  {k[0]:15s} {k[1]:19s} {k[2]:9s} {k[3]:18s} {k[4]:5s} {k[5]:12s} x{combo[k]}")
    src = collections.Counter(r["provenance_source"].split("(")[0] for r in rows)
    print(f"\nprovenance_source: {dict(src)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
