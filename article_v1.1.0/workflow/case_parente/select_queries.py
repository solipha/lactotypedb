#!/usr/bin/env python
"""Join the extracted variants to their study's target region and emit the query FASTA.

    python select_queries.py <asvs_tsv> <studies_xlsx> <out_dir>

Region comes from FoodMicrobionet's own study table, not from anything inferred here. Parente et
al. flagged their possible novel lineage in V3-V4, and reported the ecology on V1-V3 and V3-V4
only, so those two regions are carried and every other region is dropped and counted.

Their `remove_concatenated` option drops variants produced with DADA2's justConcatenate, which
joins an unmerged read pair with a run of N. Those are applied here for the same reason they
applied them: the run of N is not sequence, and a classifier that sees it is being asked to align
a gap the instrument never read.

Duplicate sequences are left uncollapsed. Their script has a `remove_duplicates` option, and collapsing
here would make the per-study counts unreadable and would hide how much of the signal is one
sequence recurring. Duplicates are counted and reported, and the FASTA carries one record per
distinct sequence with its occurrences listed, so the classifier is not asked the same question
1,000 times.

Accounting: every variant handed in leaves through exactly one named channel. The channels are
asserted to sum to the input.
"""
import argparse
import collections
import hashlib
import os
import re
import sys

import pandas as pd

# Parente et al. 2023 restricted their variant-level and ecological analyses to these two regions.
REGIONS_KEPT = ("V1-V3", "V3-V4")

ID_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("asvs_tsv")
    p.add_argument("studies_tsv",
                   help="FoodMicrobionet study table as TSV. Converted from the deposited .xlsx "
                        "outside this environment: openpyxl is not in the pinned classifier env "
                        "and adding it to satisfy a convenience read would alter a deposit-track "
                        "environment. Both checksums are recorded in data/PROVENANCE.tsv.")
    p.add_argument("out_dir")
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    asvs = pd.read_csv(args.asvs_tsv, sep="\t", dtype=str)
    # Under family scope a variant may be assigned to the family and to no genus. That is a real
    # and interesting state, not a defective row, so the blank is carried as a label rather than
    # dropped or left as a float NaN that breaks a string join.
    asvs["fmbn_genus_v138_1"] = asvs["fmbn_genus_v138_1"].fillna("<no genus>")
    asvs["seq_len"] = asvs["seq_len"].astype(int)
    n_in = len(asvs)

    studies = pd.read_csv(args.studies_tsv, sep="\t", dtype=str)
    # mindata's Study_accn joins to the study table's Seq_accn (their own loop does this).
    # Normalise both sides to str before comparing: an int on one side is silently never equal
    # to a str on the other, and the join would return empty rather than error.
    reg = (studies[["Seq_accn", "region"]]
           .dropna(subset=["Seq_accn"])
           .assign(Seq_accn=lambda d: d["Seq_accn"].astype(str).str.strip(),
                   region=lambda d: d["region"].astype(str).str.strip())
           .drop_duplicates("Seq_accn")
           .set_index("Seq_accn")["region"])

    left = set(asvs["study_accn"].astype(str).str.strip())
    if not (left & set(reg.index)):
        sys.exit(f"FATAL: study-accession key spaces are disjoint. "
                 f"asv sample={sorted(left)[:3]}, studies sample={sorted(reg.index)[:3]}")
    print(f"study keys: {len(left)} in variants, {len(reg)} in study table, "
          f"{len(left & set(reg.index))} shared, {len(left - set(reg.index))} unmatched")

    asvs["region"] = asvs["study_accn"].astype(str).str.strip().map(reg)

    # --- the four exit channels, each counted ---
    no_region = asvs["region"].isna()
    wrong_region = ~no_region & ~asvs["region"].isin(REGIONS_KEPT)
    keep = ~no_region & ~wrong_region
    concatenated = keep & asvs["sequence"].str.contains("NNN", regex=False)
    kept = keep & ~concatenated

    print(f"\nvariants handed in           : {n_in}")
    print(f"  dropped, study has no region: {int(no_region.sum())}")
    print(f"  dropped, region not in {REGIONS_KEPT}: {int(wrong_region.sum())}")
    print(f"  dropped, justConcatenate (NNN): {int(concatenated.sum())}")
    print(f"  KEPT                         : {int(kept.sum())}")
    assert int(no_region.sum()) + int(wrong_region.sum()) + int(concatenated.sum()) + \
        int(kept.sum()) == n_in, "exit channels do not sum to the input"

    sel = asvs[kept].copy()
    if sel.empty:
        sys.exit("FATAL: nothing survived selection; refusing to write an empty query set")

    print("\nkept by genus and region:")
    print(sel.groupby(["fmbn_genus_v138_1", "region"]).size().to_string())
    print(f"\nkept carrying an ambiguous base: {int((sel['has_ambiguous']=='TRUE').sum())}")

    # One record per distinct sequence. The id is a content hash, so it is stable across runs and
    # cannot collide with a different sequence; occurrences are listed in the sidecar.
    occ = collections.defaultdict(list)
    for r in sel.itertuples(index=False):
        occ[r.sequence].append((r.study_accn, r.region, r.fmbn_genus_v138_1))
    print(f"distinct sequences: {len(occ)} from {len(sel)} occurrences")

    fasta = os.path.join(args.out_dir, "queries.fasta")
    sidecar = os.path.join(args.out_dir, "queries_occurrences.tsv")
    with open(fasta, "w", newline="\n") as fh, open(sidecar, "w", newline="\n") as sh:
        sh.write("query_id\tn_occurrences\tstudies\tregions\tfmbn_genera\tseq_len\thas_ambiguous\n")
        for seq in sorted(occ):                      # sorted: no set-order leak
            qid = "q" + hashlib.sha256(seq.encode()).hexdigest()[:16]
            assert ID_RE.match(qid)
            rows = occ[seq]
            studies_s = ";".join(sorted({s for s, _, _ in rows}))
            regions_s = ";".join(sorted({r for _, r, _ in rows}))
            genera_s = ";".join(sorted({g for _, _, g in rows}))
            amb = "TRUE" if not re.fullmatch(r"[ACGT]+", seq) else "FALSE"
            fh.write(f">{qid}\n{seq}\n")
            sh.write(f"{qid}\t{len(rows)}\t{studies_s}\t{regions_s}\t{genera_s}\t{len(seq)}\t{amb}\n")
    print(f"\nwrote {fasta} and {sidecar}")


if __name__ == "__main__":
    main()
