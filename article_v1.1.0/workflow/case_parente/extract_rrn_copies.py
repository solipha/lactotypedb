#!/usr/bin/env python
"""Rebuild the 16S copy sequences from the type genomes, for the rrn filter of the artefact cascade.

    python extract_rrn_copies.py <operons_csv> <genomes_dir> <out_fasta>

LactoTypeDB deposits one 16S copy per type strain, the longest that passes every eligibility test.
A genome with several rrn operons carries copies that differ from the deposited one, by up to 172
mismatches in this family. A query matching a non-deposited copy is therefore compatible with no
reference record and looks novel while being an ordinary member of a described species. This
rebuilds every copy so those can be recognised.

The deposited tables record each copy's coordinates and its sha256, so the extraction is not
trusted on its own: every reconstructed copy is hashed and compared against the recorded value, and
the script fails if any disagree. That makes this a check, not just a transformation (recompute from the bytes, never trust a column).
"""
import argparse
import gzip
import hashlib
import os
import sys

import pandas as pd

COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, cur, buf = {}, None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def find_genome(genomes_dir, accession):
    for ext in (".fna", ".fna.gz"):
        p = os.path.join(genomes_dir, accession + ext)
        if os.path.exists(p):
            return p
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("operons_csv")
    p.add_argument("genomes_dir")
    p.add_argument("out_fasta")
    args = p.parse_args()

    ops = pd.read_csv(args.operons_csv)
    print(f"copies recorded: {len(ops)} across {ops.accession.nunique()} assemblies")

    written = 0
    hash_ok = 0
    hash_bad = []
    missing = []
    with open(args.out_fasta, "w", newline="\n") as out:
        for acc, grp in ops.groupby("accession", sort=True):     # sorted
            gpath = find_genome(args.genomes_dir, str(acc))
            if gpath is None:
                missing.append(acc)
                continue
            contigs = read_fasta(gpath)
            for r in grp.sort_values(["contig", "start"]).itertuples(index=False):
                seq = contigs.get(str(r.contig))
                if seq is None:
                    missing.append(f"{acc}:{r.contig}")
                    continue
                sub = seq[int(r.start) - 1:int(r.end)]           # 1-based inclusive
                if str(r.strand) == "-":
                    sub = revcomp(sub)
                sub = sub.upper()
                got = hashlib.sha256(sub.encode()).hexdigest()
                want = str(getattr(r, "sha256", "")).strip()
                if want and want.lower() != "nan":
                    if got == want:
                        hash_ok += 1
                    else:
                        hash_bad.append((acc, r.contig, r.start, want[:12], got[:12], len(sub),
                                         int(r.length)))
                out.write(f">{acc}|{r.contig}|{r.start}-{r.end}|{r.strand}\n{sub}\n")
                written += 1

    print(f"copies written : {written}")
    print(f"sha256 verified: {hash_ok}")
    if missing:
        print(f"MISSING inputs : {len(missing)} -> {missing[:5]}")
    if hash_bad:
        print(f"sha256 MISMATCH: {len(hash_bad)}")
        for row in hash_bad[:5]:
            print("   ", row)
        sys.exit("FATAL: reconstructed copies do not match the deposited hashes; "
                 "the coordinate convention or the genome set is wrong.")
    print(f"wrote {args.out_fasta}")


if __name__ == "__main__":
    main()
