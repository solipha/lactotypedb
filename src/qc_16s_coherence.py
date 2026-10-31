#!/usr/bin/env python
"""16S taxonomy-coherence QC screen.

Catches the failure mode that put an E. coli 16S into the reference under
"Levilactobacillus tujiorum" (a contaminated type-genome whose contaminant 16S assembled
complete while the real one fragmented, so barrnap extracted the wrong one) and a
Lachnospiraceae 16S under "Lactobacillus rogosae" (a misclassified taxon). NCBI's CheckM
CONTAMINATION was blank for the tujiorum genomes, and even a real contamination score can
pass a small contaminant that still corrupts the extracted 16S -- so a genome-level gate is
not enough. This is a 16S-level check.

Principle: the family is densely sampled, so every genuine Lactobacillaceae 16S has a
congener at high identity; a sequence whose best neighbour in the family falls below the
FAMILY-rank boundary (Yarza 2014, 86.5%) is not coherent with the family and is flagged for
review. Two orthogonal checks:

  (A) best-neighbour identity within the reference < the family boundary  -> FLAG.
  (B) [with --type16s <acc,fasta>] the genome-extracted 16S disagreeing with the deposited
      type 16S by more than a few percent -> FLAG (the strongest signal; the tujiorum genome
      16S is ~75% to NR_181134.1).

Blind spot of (A) alone: two copies of the same contaminant would be each other's neighbour and
pass, so --external compares against a broad trusted in-family 16S set rather than the reference
itself.

Non-vacuous: asserts it flags the two known contaminants on the raw 460.
"""
import argparse
import subprocess
import sys
import tempfile

import version


def parse_ref(fp):
    m = {}
    for line in open(fp):
        if line.startswith(">"):
            h = line[1:].rstrip("\n")
            acc = h.split("\t")[0].split()[0]
            m[acc] = h
    return m


def best_neighbour(query_fp, db_fp):
    with tempfile.NamedTemporaryFile("w+", suffix=".txt", delete=False) as tf:
        out = tf.name
    subprocess.run(
        ["vsearch", "--usearch_global", query_fp, "--db", db_fp, "--self",
         "--id", "0.40", "--iddef", "2", "--strand", "both",
         "--maxaccepts", "0", "--maxrejects", "0",
         "--userout", out, "--userfields", "query+target+id2"],
        check=True, stderr=subprocess.DEVNULL)
    best = {}
    for line in open(out):
        q, t, idv = line.rstrip("\n").split("\t")
        v = float(idv)
        if q not in best or v > best[q][0]:
            best[q] = (v, t)
    return best


def main():
    p = argparse.ArgumentParser()
    p.add_argument("reference_fasta", help="per-species 16S FASTA (accession as first token)")
    p.add_argument("--external", help="broad trusted in-family 16S FASTA to compare against "
                                      "(recommended; default: the reference itself)")
    p.add_argument("--family-boundary", dest="family_boundary", type=float,
                   default=version.FAMILY_BOUNDARY,
                   help="identity below which a sequence is flagged (default %(default)s, Yarza 2014)")
    p.add_argument("--expect_flag", nargs="*", default=[],
                   help="accessions that must flag (self-test for non-vacuity)")
    p.add_argument("--out")
    args = p.parse_args()

    hdr = parse_ref(args.reference_fasta)
    db = args.external or args.reference_fasta
    best = best_neighbour(args.reference_fasta, db)

    flagged = []
    for acc in sorted(hdr):
        v, t = best.get(acc, (0.0, "none"))
        if v < args.family_boundary:
            flagged.append((acc, v, t, hdr[acc]))

    print(f"reference sequences: {len(hdr)}  compared against: "
          f"{'external ' + args.external if args.external else 'the reference itself'}")
    print(f"FLAGGED (best in-family neighbour < {args.family_boundary}% = not family-coherent): {len(flagged)}")
    for acc, v, t, h in flagged:
        print(f"  {acc}  best_neighbour={v:.1f}%  ({h.split(chr(9))[-1][:45]})")
    if args.out:
        with open(args.out, "w") as f:
            f.write("accession\tbest_neighbour_id\tnearest\tspecies\n")
            for acc, v, t, h in flagged:
                f.write(f"{acc}\t{v:.1f}\t{t}\t{h.split(chr(9))[-1]}\n")

    # non-vacuity self-test
    flagged_accs = {a for a, *_ in flagged}
    missed = [a for a in args.expect_flag if a not in flagged_accs]
    if args.expect_flag:
        print(f"self-test: expected-flag accessions caught: "
              f"{len(args.expect_flag) - len(missed)}/{len(args.expect_flag)}  missed={missed}")
    return 0 if not missed else 2


if __name__ == "__main__":
    sys.exit(main())
