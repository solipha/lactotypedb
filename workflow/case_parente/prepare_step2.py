#!/usr/bin/env python
"""Cross-tabulate the two reference releases and write the step-2 query set.

    python prepare_step2.py <step1_tsv> <occurrences_tsv> <queries_fasta> <out_dir>

Two things happen here and they are separate.

The CROSS-TABULATION compares the genus label FoodMicrobionet carries, which is SILVA v138.1 and is
the release Parente et al. classified against, with the genus SILVA v138.2 returns under step 1. It
is descriptive. It says what changed between the release their conclusions rest on and the current
one, for exactly the variants they examined.

The query set for step 2 is the variants step 1 filed in the Lactobacillaceae. This is the gate the
workflow specifies: unassigner carries no label above species and cannot establish family
membership, so anything step 1 did not place in the family does not reach it. Variants that fail
that gate are written out separately and counted, never silently dropped.
"""
import argparse
import os
import sys

import pandas as pd

FAMILY = "Lactobacillaceae"


def read_fasta(path):
    seqs, cur = {}, None
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = ""
            elif cur is not None:
                seqs[cur] += ln.strip()
    return seqs


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("step1_tsv")
    p.add_argument("occurrences_tsv")
    p.add_argument("queries_fasta")
    p.add_argument("out_dir")
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    s1 = pd.read_csv(args.step1_tsv, sep="\t", dtype=str).fillna("")
    occ = pd.read_csv(args.occurrences_tsv, sep="\t", dtype=str).fillna("")
    seqs = read_fasta(args.queries_fasta)

    # Key spaces must coincide; a silent empty join would look like "no coverage".
    k1, k2, k3 = set(s1["id"]), set(occ["query_id"]), set(seqs)
    if not (k1 == k2 == k3):
        sys.exit(f"FATAL: query id sets differ. step1={len(k1)} occ={len(k2)} fasta={len(k3)}; "
                 f"step1-only={sorted(k1-k2)[:3]} occ-only={sorted(k2-k1)[:3]}")
    print(f"query ids agree across all three inputs: {len(k1)}")

    df = s1.merge(occ, left_on="id", right_on="query_id", how="inner")
    assert len(df) == len(s1)

    df["v138_1_genus"] = df["fmbn_genera"]          # may be multi-valued if a sequence recurs
    df["v138_2_genus"] = df["genus"].replace("", "<unassigned>")
    df["v138_2_family"] = df["family"].replace("", "<unassigned>")

    print("\n=== family call, SILVA v138.2 (step 1) ===")
    print(df["v138_2_family"].value_counts().to_string())

    print("\n=== genus: FoodMicrobionet v138.1 (rows) vs SILVA v138.2 (columns) ===")
    ct = pd.crosstab(df["v138_1_genus"], df["v138_2_genus"])
    print(ct.to_string())
    ct.to_csv(os.path.join(args.out_dir, "release_crosstab.tsv"), sep="\t", lineterminator="\n")

    print("\n=== by region, distinct sequences ===")
    print(pd.crosstab(df["regions"], df["v138_2_genus"]).to_string())

    in_fam = df["v138_2_family"] == FAMILY
    print(f"\nin {FAMILY}: {int(in_fam.sum())} of {len(df)}; "
          f"excluded from step 2: {int((~in_fam).sum())}")

    if int((~in_fam).sum()):
        out_ex = os.path.join(args.out_dir, "excluded_not_in_family.tsv")
        df.loc[~in_fam, ["id", "v138_2_family", "family_boot", "v138_1_genus",
                         "regions", "studies", "n_occurrences"]].to_csv(
            out_ex, sep="\t", index=False, lineterminator="\n")
        print(f"wrote {out_ex}")

    step2_fa = os.path.join(args.out_dir, "step2_queries.fasta")
    with open(step2_fa, "w", newline="\n") as fh:
        for qid in sorted(df.loc[in_fam, "id"]):     # sorted: no set-order leak
            fh.write(f">{qid}\n{seqs[qid]}\n")
    print(f"wrote {step2_fa} ({int(in_fam.sum())} sequences)")

    df.to_csv(os.path.join(args.out_dir, "step1_joined.tsv"), sep="\t",
              index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
