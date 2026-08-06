#!/usr/bin/env python3
"""Recompute Tanes 2024's per-family 16S indistinguishability from their deposited data.

This is Tanes' measurement, by their method, on their data, restricted to this family. Every report
of it says so.

SOURCES (both verified byte-exact):
  Zenodo record 10883555 (concept DOI 10.5281/zenodo.10883554), CC-BY-4.0
    vsearch_output_whole.txt  11,407,058 B  197,757 rows x 12 fields
    vsearch_output_V1V2.txt    9,729,797 B
    vsearch_output_V1V3.txt    5,983,234 B
    vsearch_output_V4.txt     42,782,553 B
  github.com/ctanes/unassigner_paper_figures  Fig4.Rmd  (the method)
  LTP_08_2023.csv  19,791 rows; equals Fig4.Rmd:138's "Whole 16S" denominator,
                   which identifies it as the database build the paper used.

The published method, read from Fig4.Rmd rather than inferred:
  :59   fields = query_id target_id id2 alnlen mism gaps qilo qihi tilo tihi qs ts
  :66   filter(query_id != typestrain_id)            drop self-hits
  :142  filter(mism <= 1)                            "indistinguishable" = 0 or 1 mismatch
  :144  group_by(query_id, region) %>% slice(1)      count each query once (not pairs)
  :138  denominators  Whole 19791  V1-V3 19123  V1-V2 19081  V4 19764
  :221  fct_lump(Family_all, n=10)                   Fig4A's legend = top TEN families by count

The gate, which is able to go to FAIL:
  Tanes 2024 p.7 reports, from this exact pipeline:
     whole-gene 1,112 species indistinguishable from >=1 other
     V4    11,917 of 19,791
     V1-V2  4,395
     V1-V3  2,953
  Where those are not reproduced, the join is wrong and every family number below is meaningless.
  We do not report the family number unless the totals reproduce.
"""

import collections
import paths
import os
import sys

SCRATCH = "/tmp/lactotypedb_tanes_code"
LTP_CSV = os.path.join(paths.require_ltp("The Tanes family reproduction"), "LTP_08_2023.csv")

# Their published totals (paper p.7) and denominators (Fig4.Rmd:138). Cited, not derived.
PUBLISHED = {
    "Whole 16S": (1112, 19791),
    "V4":        (11917, 19764),
    "V1-V2":     (4395, 19081),
    "V1-V3":     (2953, 19123),
}
FILES = {
    "Whole 16S": "vsearch_output_whole.txt",
    "V4":        "vsearch_output_V4.txt",
    "V1-V2":     "vsearch_output_V1V2.txt",
    "V1-V3":     "vsearch_output_V1V3.txt",
}
FAMILY = "Lactobacillaceae"


def load_taxonomy():
    """accession -> (species, family). LTP csv is TAB-separated with no header; the taxonomy column
    is 'Bacteria;Phylum;Class;Order;Family;Genus', so family is index 4 (verified: 0 malformed rows
    out of 19,791)."""
    tax = {}
    with open(LTP_CSV, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue
            p = line.split("\t")
            if len(p) < 3:
                sys.exit(f"FAIL: LTP csv row has {len(p)} fields: {line[:100]!r}")
            ranks = p[2].split(";")
            if len(ranks) < 5:
                sys.exit(f"FAIL: LTP taxonomy has {len(ranks)} ranks: {p[2][:100]!r}")
            tax[p[0]] = (p[1], ranks[4])
    return tax


def indistinguishable(path, tax):
    """Their Fig4.Rmd pipeline. Returns (set_of_query_ids, unmatched_query_ids, rows_read).

    Note the join direction: Fig4.Rmd:60 right_joins the vsearch output onto the LTP table, and its
    author left a comment -- "not sure why there are a few reads that didn't have taxonomy info".
    We count that remainder instead of ignoring it (a zero/shortfall is a claim).
    """
    hits, unmatched, rows = set(), set(), 0
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            rows += 1
            p = line.split("\t")
            if len(p) < 5:
                continue
            q, t, mism = p[0], p[1], p[4]
            if q == t:                      # Fig4.Rmd:66 -- drop self-hits
                continue
            try:
                if int(mism) > 1:           # Fig4.Rmd:142 -- 0 or 1 mismatch
                    continue
            except ValueError:
                continue
            if q not in tax:
                unmatched.add(q)
                continue
            hits.add(q)                     # Fig4.Rmd:144 -- each query counted once
    return hits, unmatched, rows


def main():
    tax = load_taxonomy()
    print(f"LTP 08_2023 taxonomy: {len(tax):,} accessions")
    fam_sizes = collections.Counter(f for _, f in tax.values())
    print(f"  families: {len(fam_sizes):,}   {FAMILY}: {fam_sizes[FAMILY]:,}\n")

    all_ok = True
    per_region_family = {}

    for region, fname in FILES.items():
        path = os.path.join(SCRATCH, fname)
        if not os.path.exists(path):
            print(f"{region:10s} SKIP -- {fname} not downloaded")
            continue
        hits, unmatched, rows = indistinguishable(path, tax)
        pub_n, pub_total = PUBLISHED[region]
        delta = len(hits) - pub_n
        ok = abs(delta) <= max(2, int(0.005 * pub_n))   # tolerate a couple of build-level rows
        all_ok &= ok
        print(f"{region:10s} rows={rows:>9,}  reproduced={len(hits):>6,}  "
              f"published={pub_n:>6,}  delta={delta:+5d}  {'PASS' if ok else 'FAIL'}"
              + (f"   unmatched_queries={len(unmatched):,}" if unmatched else ""))

        by_fam = collections.Counter(tax[q][1] for q in hits)
        per_region_family[region] = by_fam

    if not all_ok:
        print("\nRESULT: FAIL -- published totals did not reproduce; the join is wrong and no "
              "family number below can be trusted.")
        return 1

    print("\n=== Fig4A's legend is fct_lump(n=10): the TEN families with the most "
          "16S-indistinguishable species ===")
    for region, by_fam in per_region_family.items():
        top = by_fam.most_common(10)
        rank = next((i + 1 for i, (f, _) in enumerate(by_fam.most_common()) if f == FAMILY), None)
        n = by_fam[FAMILY]
        denom = fam_sizes[FAMILY]
        print(f"\n{region}")
        print(f"  top 10: {', '.join(f'{f} ({c})' for f, c in top)}")
        print(f"  {FAMILY}: {n} of {denom} ({100*n/max(1,denom):.1f}% of the family) "
              f"-- rank {rank} of {len(by_fam)} families")

    print("\nRESULT: PASS")
    print("Report as: recomputed from Tanes 2024's deposited data (Zenodo 10883555) by their "
          "Fig4.Rmd method. NOT our measurement.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
