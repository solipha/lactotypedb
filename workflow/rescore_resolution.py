#!/usr/bin/env python
"""Re-score resolution on the CANONICAL species basis, from cached unassign outputs (no re-align).

Basis (outputs/v1.0.0/tables/database_universe_accounting.csv + database_universe_counts.csv):
  - species count = `species_with_usable_16S` = 434 representatives (is_species_representative=TRUE:
    the 423 plain-species + 11 autonyms). The 26 heterotypic subspecies fold into their species and
    are not separate species, so they are excluded from the species denominator (a naive count over
    all 460 entries over-weights multi-subspecies species: reuteri x9, delbrueckii x6, ...).
  - collapse uses `species_binomial`, which folds the 2 stale-genus synonyms
    (Lactobacillus casei subsp. pseudoplantarum -> Lacticaseibacillus casei; ...futsaii... ->
    Companilactobacillus futsaii) into their current species. A naive subsp-strip double-counts them.

HEADLINE = species basis (434 reps). Footnotes: entry basis (all 460, canonical collapse) and the
strict subspecies count (compatible set == the exact own label, over 460). The strict count also
serves the cache-validation guard: the re-score must reproduce the cell's existing summary at one of
these bases, else the cached alignment does not belong to the cell (stale) -> flagged RED.
"""
import argparse
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths
from classify import parse_output, compatible_sets, DEFAULT_REF

ORDER = ["full_length", "V1-V2", "V1-V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V3", "V6"]
ACCOUNTING = os.path.join(paths.DB_OUTPUT_ROOT, "tables", "database_universe_accounting.csv")


def load_accounting(fp=ACCOUNTING):
    """acc -> species_binomial ; acc -> is_representative ; acc -> reference label ; label -> species_binomial."""
    acc_sp, acc_rep, acc_name, name_sp = {}, {}, {}, {}
    with open(fp) as f:
        for r in csv.DictReader(f):
            name_sp[r["name"]] = r["species_binomial"]
            if r["accession"]:
                acc_sp[r["accession"]] = r["species_binomial"]
                acc_rep[r["accession"]] = (r["is_species_representative"].strip().upper() == "TRUE")
                acc_name[r["accession"]] = r["name"]
    return acc_sp, acc_rep, acc_name, name_sp


def _naive(label):
    return re.sub(r" subsp\..*", "", label)


def old_resolution(res_dir):
    fp = os.path.join(res_dir, "resolution_summary.tsv")
    d = {}
    if not os.path.exists(fp):
        return d
    with open(fp) as f:
        h = f.readline().rstrip("\n").split("\t")
        try:
            ri, xi = h.index("region"), h.index("resolution")
        except ValueError:
            return d
        for line in f:
            v = line.rstrip("\n").split("\t")
            if len(v) > max(ri, xi):
                d[v[ri]] = float(v[xi])
    return d


def rescore(res_dir, acc_sp, acc_rep, acc_name, name_sp):
    old = old_resolution(res_dir)
    out, mismatches = [], []
    for region in ORDER:
        tsv = os.path.join(res_dir, f"{region}_unassign", "unassigner_output.tsv")
        if not os.path.exists(tsv):
            continue
        seen, by_query = parse_output(tsv)
        results = compatible_sets(seen, by_query)
        n_rep = res_rep = n_entry = res_entry = res_subsp = res_resub = na_rep = 0
        for r in results:
            q_canon = acc_sp.get(r.query_id)
            if q_canon is None:
                continue
            comp_names = {s for s, _ in r.compatible}
            comp_canon = {name_sp.get(s, _naive(s)) for s in comp_names}
            resolved_sp = (comp_canon == {q_canon})                               # canonical species collapse
            resolved_resub = ({_naive(s) for s in comp_names} == {_naive(acc_name.get(r.query_id, ""))})
            resolved_strict = (r.n_compatible == 1 and acc_name.get(r.query_id) in comp_names)
            n_entry += 1
            res_entry += resolved_sp
            res_resub += resolved_resub
            res_subsp += resolved_strict
            if acc_rep.get(r.query_id):                                            # 434-species basis (headline)
                n_rep += 1
                res_rep += resolved_sp
                na_rep += (r.call == "not_assigned")
        if n_entry == 0:
            continue
        subsp_frac, entry_frac = res_subsp / n_entry, res_entry / n_entry
        resub_frac, rep_frac = res_resub / n_entry, (res_rep / n_rep if n_rep else 0.0)
        # cache-integrity guard: the inline summary was written either subspecies-strict (original hard
        # runs) or with the naive subsp-strip species-entry that resolution.py writes. Reproduce one
        # of those. The canonical (species_binomial) basis differs by the stale-synonym
        # unification, so it is the headline rather than a validation basis. Matching neither => stale cache.
        if region in old and all(abs(x - old[region]) > 0.0015 for x in (subsp_frac, resub_frac)):
            mismatches.append((region, subsp_frac, resub_frac, old[region]))
        out.append((region, n_rep, res_rep, rep_frac, entry_frac, subsp_frac, na_rep))
    return out, mismatches


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("res_dirs", nargs="+")
    ap.add_argument("--reference", default=DEFAULT_REF)  # kept for CLI compatibility
    args = ap.parse_args()
    acc_sp, acc_rep, acc_name, name_sp = load_accounting()
    print(f"canonical accounting: {len(acc_sp)} accessions, "
          f"{sum(1 for v in acc_rep.values() if v)} species representatives")
    any_bad = False
    for res_dir in args.res_dirs:
        res_dir = res_dir.rstrip("/")
        out, mismatches = rescore(res_dir, acc_sp, acc_rep, acc_name, name_sp)
        summ = os.path.join(res_dir, "resolution_summary_species.tsv")
        with open(summ, "w") as f:
            f.write("region\tthreshold\tn\tn_resolved\tresolution\tresolution_entry460\t"
                    "resolution_subsp\tnot_assigned\n")
            for (region, n_rep, res_rep, r_sp, r_entry, r_subsp, na) in out:
                f.write(f"{region}\t\t{n_rep}\t{res_rep}\t{r_sp:.4f}\t{r_entry:.4f}\t{r_subsp:.4f}\t{na}\n")
        print(f"{os.path.basename(res_dir)}: {len(out)} region(s) -> {os.path.basename(summ)}")
        for (region, n_rep, res_rep, r_sp, r_entry, r_subsp, na) in out:
            flag = f"  [not_assigned={na}]" if na else ""
            print(f"    {region:<12} species(/{n_rep})={r_sp:.4f}  entry460={r_entry:.4f}  subsp={r_subsp:.4f}{flag}")
        if mismatches:
            any_bad = True
            print(f"  [RED] {len(mismatches)} region(s) match the old summary at no basis (stale cache):")
            for region, subsp, resub, oldv in mismatches:
                print(f"        {region}: subsp={subsp:.4f} resub={resub:.4f} vs summary {oldv:.4f}")
        elif old_resolution(res_dir):
            print("    validation OK: re-score reproduces the existing summary")
    return 0 if not any_bad else 2


if __name__ == "__main__":
    sys.exit(main())
