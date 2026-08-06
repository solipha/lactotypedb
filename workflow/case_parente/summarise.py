#!/usr/bin/env python
"""Join step 1 and step 2 and report the case.

    python summarise.py <step1_joined_tsv> <step2_compatible_sets_tsv> <out_dir>

The four outcomes are mutually exclusive: resolved (compatible set of
exactly one species), ambiguous (two or more), no call (empty set). "Misassigned" cannot be scored
here, because these are environmental variants with no known true species; that is the whole point
of the case and it is why the fourth outcome is absent rather than zero.

An empty compatible set is not yet a novelty finding. It is the state in which novelty becomes testable,
because every one of the family's species that carries a record has been ruled out. Confirmation
needs genome data (Chun et al. 2018). Nothing here decides it.
"""
import argparse
import os

import pandas as pd

CALL_LABEL = {"assigned": "resolved", "ambiguous": "ambiguous", "not_assigned": "no call"}


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("step1_joined")
    p.add_argument("step2_sets")
    p.add_argument("out_dir")
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    s1 = pd.read_csv(args.step1_joined, sep="\t", dtype=str).fillna("")
    s2 = pd.read_csv(args.step2_sets, sep="\t", dtype=str).fillna("")

    df = s1.merge(s2, left_on="id", right_on="query_id", how="inner")
    print(f"step 1 in-family: {(s1['v138_2_family']=='Lactobacillaceae').sum()}   "
          f"step 2 scored: {len(s2)}   joined: {len(df)}")
    assert len(df) == len(s2), "step 2 returned queries step 1 did not send"

    df["outcome"] = df["call"].map(CALL_LABEL)
    df["n_occurrences"] = df["n_occurrences"].astype(int)
    assert df["outcome"].notna().all()

    print("\n=== outcome, distinct sequences ===")
    print(df["outcome"].value_counts().to_string())
    print("\n=== outcome, weighted by occurrences ===")
    print(df.groupby("outcome")["n_occurrences"].sum().to_string())

    print("\n=== outcome by SILVA v138.2 genus (distinct sequences) ===")
    print(pd.crosstab(df["v138_2_genus"], df["outcome"]).to_string())

    print("\n=== outcome by region ===")
    print(pd.crosstab(df["regions"], df["outcome"]).to_string())

    # Parente et al.'s flagged case: the genus they called Holzapfelia, in V3-V4.
    case = df[(df["v138_1_genus"] == "Holzapfelia") & (df["regions"] == "V3-V4")]
    print(f"\n=== THE FLAGGED CASE: FoodMicrobionet 'Holzapfelia', V3-V4 ({len(case)} sequences) ===")
    print(pd.crosstab(case["v138_2_genus"], case["outcome"]).to_string())
    print("\nper-sequence detail:")
    cols = ["id", "v138_2_genus", "genus_boot", "outcome", "n_compatible",
            "compatible_species", "n_occurrences", "studies"]
    print(case[cols].sort_values(["v138_2_genus", "outcome"]).to_string(index=False))

    # The control: Dellaglioa algida and D. carnosa carry byte-identical full-length sequences in
    # the reference, so no method can separate them. A resolved call to either, alone, would mean
    # the scoring is wrong. This check exists to be capable of failing.
    dell = df[df["v138_2_genus"] == "Dellaglioa"]
    bad = dell[(dell["outcome"] == "resolved") &
               (dell["compatible_species"].isin(["Dellaglioa algida", "Dellaglioa carnosa"]))]
    print(f"\n=== CONTROL: Dellaglioa algida/carnosa are byte-identical in the reference ===")
    print(f"Dellaglioa sequences scored: {len(dell)}")
    print(f"resolved to algida or carnosa alone: {len(bad)}  "
          f"({'PASS, none, as the reference requires' if bad.empty else 'FAIL'})")
    if not bad.empty:
        print(bad[cols].to_string(index=False))

    out = os.path.join(args.out_dir, "case_summary.tsv")
    df[cols + ["v138_1_genus", "regions"]].sort_values(
        ["v138_2_genus", "regions", "outcome"]).to_csv(
        out, sep="\t", index=False, lineterminator="\n")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
