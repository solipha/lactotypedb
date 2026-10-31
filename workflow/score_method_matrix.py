#!/usr/bin/env python3
"""Score the {DADA2, IDTAXA} x {ltp_stock, ltp_sub} completeness experiment into the matrix schema.

Reads the R runners' raw per-query tables and produces the same category counts the Unassigner
matrix uses, so all three methods land in one comparable table. Same nomenclature reconciliation as
score_matrix.py (LTP carries 3-year-old names; a genus transfer must not be scored as a miss), same
exhaustive categories asserted to sum to n.

Raw formats:
  DADA2  : method reference axis level query_id label matched   (matched = "Genus sp1/sp2" or "")
  IDTAXA : method reference axis level query_id expected matched (matched = "Genus species" or "")

The compatible set per query:
  DADA2  : assignSpecies puts one Genus and a "/"-joined Species list -> {Genus sp for sp in list}.
  IDTAXA : {matched} if non-empty else {} (it names at most one species).

CATEGORIES (identical to the Unassigner matrix):
  resolution   : correct1 / wrong1 / ambiguous / none
  falsenovelty : correct / false_novel / wrong_only

The false-novelty axis scores the non-type benchmark only, each query against the species
unified_score.py reads from validation/conspecific_benchmark.tsv, whatever label the runner
recorded. A query from a type-material or quarantined assembly leaves the denominator.
"""
import collections
import csv
import glob
import os
import re
import sys

_SUBSP = re.compile(r"\s+subsp\..*$")
import paths  # noqa: E402
import unified_score as us  # noqa: E402
CLS = paths.CLASSIFIER_OUT
RAW = f"{CLS}/method_matrix"
CANON = f"{CLS}/canonical_species.tsv"


def collapse(n): return _SUBSP.sub("", (n or "").strip())
def epithet(n):
    p = collapse(n).split()
    return p[1] if len(p) > 1 else ""


def load_map(fp, k, v):
    m = {}
    with open(fp) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            m[row[k]] = row[v]
    if not m:
        sys.exit(f"FAIL: {fp} empty")
    return m


def main():
    acc2sp = load_map(CANON, "accession", "species_binomial")
    ours = {collapse(v) for v in acc2sp.values()}
    by_ep = collections.defaultdict(set)
    for b in ours:
        by_ep[epithet(b)].add(collapse(b).split()[0])
    homonyms = {e for e, g in by_ep.items() if len(g) > 1}
    print(f"ground truth: {len(acc2sp)} accessions, {len(ours)} species; homonym epithets {len(homonyms)}")

    def hits(called, expected):
        c, e = collapse(called), collapse(expected)
        if c == e:
            return True
        ce, ee = epithet(called), epithet(expected)
        return bool(ce) and ce == ee and ee not in homonyms

    def matched_set(method, matched):
        matched = (matched or "").strip()
        if not matched:
            return []
        if method == "DADA2":
            toks = matched.split()
            genus, sp = toks[0], " ".join(toks[1:])
            return [f"{genus} {s}" for s in sp.split("/") if s]
        return [matched]           # IDTAXA: single species

    rows_out = []
    for raw in sorted(glob.glob(f"{RAW}/*_ltp_raw.tsv")):
        with open(raw) as f:
            rd = list(csv.DictReader(f, delimiter="\t"))
        # group by (reference, axis, level)
        cells = collections.defaultdict(list)
        for row in rd:
            cells[(row["method"], row["reference"], row["axis"], row["level"])].append(row)

        for (method, ref, axis, lvl), qrows in sorted(cells.items()):
            if axis != "resolution":
                qrows = [row for row in qrows if us.expected_for(axis, row["query_id"])]
            n = len(qrows)
            cnt = collections.Counter()
            recon = 0
            for row in qrows:
                qid = row["query_id"]
                if axis == "resolution":
                    expected = acc2sp.get(qid)
                else:
                    expected = us.expected_for(axis, qid)
                if not expected:
                    sys.exit(f"FAIL: {method} {ref} {axis} {lvl}: query {qid} has no expected label")
                mset = matched_set(method, row.get("matched"))
                rels = [hits(m, expected) for m in mset]
                any_hit = any(rels)
                if any_hit and not all(collapse(m) == collapse(expected) for m in mset):
                    recon += 1
                if axis == "resolution":
                    if len(mset) == 0:
                        cnt["none"] += 1
                    elif len(mset) == 1:
                        cnt["correct1" if any_hit else "wrong1"] += 1
                    else:
                        cnt["ambiguous"] += 1
                else:
                    if len(mset) == 0:
                        cnt["false_novel"] += 1
                    elif any_hit:
                        cnt["correct"] += 1
                    else:
                        cnt["wrong_only"] += 1

            cats = (("correct1", "wrong1", "ambiguous", "none") if axis == "resolution"
                    else ("correct", "false_novel", "wrong_only"))
            tot = sum(cnt[c] for c in cats)
            if tot != n:
                sys.exit(f"FAIL: {method} {ref} {axis} {lvl} categories sum {tot} != {n}")
            for c in cats:
                rows_out.append(dict(method=method, reference=ref, axis=axis, region=lvl,
                                     category=c, n=n, count=cnt[c], value=round(cnt[c] / n, 6),
                                     reconciled=recon))
            keycats = "  ".join(f"{c}={cnt[c]}" for c in cats)
            print(f"  {method:7s} {ref:10s} {axis:12s} {lvl:12s} n={n:5d}  {keycats}")

    out = f"{RAW}/method_matrix.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows_out)
    print(f"\nwrote {out}  ({len(rows_out)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
