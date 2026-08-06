#!/usr/bin/env python
"""Build the query set for one FoodMicrobionet study, for the three-stage classifier.

    python build_queries.py <asvs_tsv> <study_accn> <out_dir>

One record per distinct sequence, with an occurrence sidecar. The identifier is a content hash, so
it is stable across runs and cannot collide with a different sequence, and every downstream join
keys on it.

What this step leaves undone, and why. No region filter and no genus filter. `select_queries.py` in the
sibling FoodMicrobionet case applies both, because that case reproduces the scope of the study it
re-examines. Here the study is the unit and stage 1 decides family membership on the sequence, so
imposing a second selection would answer a narrower question than the one asked.

The justConcatenate (NNN) screen is kept, for the reason the sibling case keeps it: the run of N is
not sequence, and a classifier asked to align it is being asked to align a gap the instrument never
read. It is reported rather than assumed, so a study where it removes nothing says so.

A stated limitation, carried into the run log rather than left implicit. The input table was
extracted under FoodMicrobionet's own family label, so a variant this study holds that
FoodMicrobionet did not file in the Lactobacillaceae is absent before stage 1 sees it. That is
one-directional: the pre-filter can only lose variants, never add wrong ones, and the loss is
unmeasured. Removing it needs the mindata objects, which are a separate Zenodo download. Recording
it here keeps the family gate from being read as unconditioned.

Accounting: every variant handed in leaves through exactly one named channel, and the channels are
asserted to sum to the input.
"""
import argparse
import collections
import csv
import hashlib
import os
import re
import sys

ID_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("asvs_tsv")
    p.add_argument("study_accn")
    p.add_argument("out_dir")
    p.add_argument("--studies-tsv", required=True,
                   help="FoodMicrobionet's own Studies table. The region is READ from its `region` "
                        "field and never inferred from the sequence, because region is a property "
                        "of the study's protocol and deriving it here would be a second, "
                        "unvalidated region call.")
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    with open(a.asvs_tsv, newline="") as fh:
        allrows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in allrows if r["study_accn"].strip() == a.study_accn]
    n_in = len(rows)
    if not n_in:
        studies = sorted({r["study_accn"].strip() for r in allrows})
        sys.exit(f"FATAL: no rows for study {a.study_accn!r}. A zero from a selection is a claim, "
                 f"not an answer. Studies present: {studies[:6]} "
                 f"... ({len(studies)} total)")

    # --- exit channels, each counted, asserted to sum ---
    concatenated = [r for r in rows if "NNN" in r["sequence"]]
    kept = [r for r in rows if "NNN" not in r["sequence"]]
    print(f"variants handed in for {a.study_accn}: {n_in}")
    print(f"  dropped, justConcatenate (NNN): {len(concatenated)}")
    print(f"  KEPT                          : {len(kept)}")
    assert len(concatenated) + len(kept) == n_in, "exit channels do not sum to the input"
    if not kept:
        sys.exit("FATAL: nothing survived selection; refusing to write an empty query set")

    # The reverse-complement flag is FoodMicrobionet's own, per study. It is applied by the
    # extractor upstream, so it must be uniform within a study here; a mixed value would mean the
    # rows came from two objects and the orientation of half of them is unknown.
    flags = sorted({r["rev_compl_flag"] for r in kept})
    if len(flags) != 1:
        sys.exit(f"FATAL: rows carry more than one reverse-complement flag {flags}; the study's "
                 "orientation is not single-valued and the query set would mix two frames")
    print(f"  reverse-complement flag (applied upstream by the extractor): {flags[0]}")

    occ = collections.defaultdict(list)
    for r in kept:
        occ[r["sequence"]].append(r)
    print(f"  distinct sequences: {len(occ)} from {len(kept)} occurrences")

    fasta = os.path.join(a.out_dir, "queries.fasta")
    sidecar = os.path.join(a.out_dir, "queries_occurrences.tsv")
    abundance = os.path.join(a.out_dir, "queries_abundance.tsv")
    region_tsv = os.path.join(a.out_dir, "feat_region.tsv")

    # The region, read from the study's own record before anything is written. Resolved here rather
    # than by the caller, so a re-run of this script cannot leave the rank rule two steps later
    # without a region to key on.
    with open(a.studies_tsv, newline="") as fh:
        srows = list(csv.DictReader(fh, delimiter="\t"))
    match = [r for r in srows if any((v or "").strip() == a.study_accn for v in r.values())]
    if len(match) != 1:
        sys.exit(f"FATAL: {a.study_accn!r} matches {len(match)} rows of {a.studies_tsv}. The region "
                 f"must resolve to exactly one study record; zero is a broken lookup and more than "
                 f"one means the accession is not a key.")
    region = (match[0].get("region") or "").strip()
    if not region:
        sys.exit(f"FATAL: the study record for {a.study_accn!r} carries an empty region field. An "
                 f"absent region is not a region to infer.")
    print(f"  region, from the study record: {region}")

    lens = collections.Counter()
    seen_ids = {}
    # LF pinned on write; a stray CR would survive into a FASTA header downstream.
    with open(fasta, "w", newline="\n") as fh, \
         open(sidecar, "w", newline="\n") as sh, \
         open(abundance, "w", newline="\n") as ah:
        sh.write("feature\tstudy_accn\tn_occurrences\tasv_indices\tfmbn_genera\tseq_len\n")
        ah.write("feature\tsize\n")
        for seq in sorted(occ):                       # sorted: no set-order leak
            fid = "f" + hashlib.sha256(seq.encode()).hexdigest()[:16]
            assert ID_RE.match(fid)
            # The hash is truncated to 16 hex characters, so a collision is possible in principle and
            # would silently merge two sequences under one key. Asserted rather than reasoned about,
            # because every downstream join uses this id.
            if fid in seen_ids:
                sys.exit(f"FATAL: feature id {fid} collides between two distinct sequences. "
                         f"Lengthen the hash; do not deduplicate.")
            seen_ids[fid] = seq
            rs = occ[seq]
            idx = ";".join(sorted({r["asv_index"] for r in rs}))
            gen = ";".join(sorted({(r["fmbn_genus_v138_1"] or "<no genus>") for r in rs}))
            lens[len(seq)] += 1
            fh.write(f">{fid}\n{seq}\n")
            sh.write(f"{fid}\t{a.study_accn}\t{len(rs)}\t{idx}\t{gen}\t{len(seq)}\n")
            ah.write(f"{fid}\t{len(rs)}\n")

    # feat_region.tsv is keyed on feat_id, so it is ORDERED on feat_id. Emitting it inside the loop
    # above wrote it in sequence order, which is a different ordering of the same set and makes two
    # correct runs differ byte for byte.
    with open(region_tsv, "w", newline="\n") as rh:
        rh.write("feat_id\tregion\n")
        for fid in sorted(seen_ids):
            rh.write(f"{fid}\t{region}\n")

    # The ambiguity screen above removes the literal `NNN` alone, so a single N or any IUPAC
    # degeneracy reaches here. `dada2::assignSpecies` rejects every non-ACGT sequence, so a study
    # carrying them would move a denominator with nothing in the output saying so. Counted and
    # reported rather than assumed clean.
    degenerate = sorted({ch for s in seen_ids.values() for ch in set(s) - set("ACGT")})
    n_degenerate = sum(1 for s in seen_ids.values() if set(s) - set("ACGT"))
    print(f"  sequence length distribution: {dict(sorted(lens.items()))}")
    print(f"  non-ACGT characters present  : {degenerate or 'none'}"
          + (f"  in {n_degenerate} of {len(seen_ids)} sequences" if degenerate else ""))
    if degenerate:
        print(f"  NOTE: {n_degenerate} sequence(s) carry a degenerate base and will be rejected by "
              f"dada2::assignSpecies; the exact-match denominator is not {len(seen_ids)}.")
    print(f"\nwrote {fasta}\n      {sidecar}\n      {abundance}\n      {region_tsv}")


if __name__ == "__main__":
    main()
