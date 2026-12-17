#!/usr/bin/env python3
"""Make the run's own copies of the user's files, and stop where the sequences cannot be what --region says.

    python read_input.py --input <queries.fasta> --region V3-V4 --regions <release>/regions/reference --out <run folder>
                         [--seqtab <counts.tsv>]

The copies have no byte-order mark and no carriage returns (files saved on Windows), capital letters, and names that end
at the first space or semicolon, so `sq1;size=10;`, as DADA2 and vsearch write it, is sq1.

The run stops, before it writes anything, where a record has no name of its own, no sequence, or another letter than A, C,
G and T, and in two cases that would change the result without a message: more than half of the sequences still carry a
primer of the region, or fewer than half lie in the region. The second is a vsearch search of up to 200 sequences against
the type strains' sequences cut to the region. Sequences of other families lie in it as well, and so do reads that cover
a part of it, so a region inside the one given is not noticed.

Writes queries.fasta, feat_region.tsv (the region of every sequence, which steps 3 and 4 read) and seqtab.tsv.
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths  # noqa: E402

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]", "M": "[AC]",
         "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]"}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
# Chosen values. With the two of the region test, at least 90% of the sequences lie in their own region and at most 21%
# in another one, over the nine regions of the type strains and of 200 random bacteria of SILVA outside the order
# Lactobacillales. At an identity of 0.5, sequences of V6 align to every region.
SAMPLE = 200            # sequences searched for the test of the region
IN_REGION = 0.9         # the part of a sequence that has to align to the region
IDENTITY = 0.6          # and the identity over it
END = 45                # nt at each end in which a primer is looked for: the primer, and a barcode before it


def stop(message):
    sys.exit("FATAL: " + message)


def text_of(path):
    with open(path, encoding="utf-8-sig", newline=None) as fh:
        return fh.read()


def some(names):
    return f"{len(names)} ({' '.join(names[:3])}{' ...' if len(names) > 3 else ''})"


def read_queries(path):
    """[(name, sequence)]"""
    recs = []
    for line in text_of(path).split("\n"):
        line = line.strip()
        if line.startswith(">"):
            recs.append([re.split(r"[;\s]", line[1:].strip(), maxsplit=1)[0], []])
        elif line and not recs:
            stop(f"{path} is no FASTA file. Its first line has to begin with '>'.")
        elif line:
            recs[-1][1].append(line.upper())
    recs = [(n, "".join(s)) for n, s in recs]
    if not recs:
        stop(f"{path} holds no sequence.")
    for wrong, names in (("records without a name", ["?" for n, _s in recs if not n]),
                         ("records without a sequence", [n for n, s in recs if not s]),
                         ("names that occur twice", [n for n, c in collections.Counter(n for n, _s in recs).items() if c > 1]),
                         ("sequences with other letters than A, C, G and T", [n for n, s in recs if set(s) - set("ACGT")])):
        if names:
            stop(f"{wrong}: {some(names)} in {path}. Correct them or take them out, and run again.")
    return recs


def check_region(recs, region, regions):
    with open(os.path.join(paths.REPO, "src", "primers.tsv"), newline="") as fh:
        p = next(r for r in csv.DictReader(fh, delimiter="\t") if r["region"] == region)
    ends = [q for s in (p["fwd_primer"], p["rev_primer"]) for q in (s, s.translate(COMPLEMENT)[::-1])]
    primer = re.compile("|".join("".join(IUPAC[c] for c in q) for q in ends))
    n = sum(bool(primer.search(s[:END]) or primer.search(s[-END:])) for _n, s in recs)
    if 2 * n > len(recs):
        stop(f"{n} of {len(recs)} sequences still carry a primer of {region} at an end ({p['fwd_name']} {p['fwd_primer']}, "
             f"{p['rev_name']} {p['rev_primer']}). Remove the primers, for example with cutadapt. If you did, check --region.")
    reference = os.path.join(regions, f"{region}.fasta")
    tested = recs[::max(1, -(-len(recs) // SAMPLE))]
    with tempfile.TemporaryDirectory() as tmp:
        q, hits = os.path.join(tmp, "q.fasta"), os.path.join(tmp, "hits.tsv")
        with open(q, "w") as fh:
            fh.writelines(f">{i}\n{s}\n" for i, (_n, s) in enumerate(tested))
        subprocess.run(["vsearch", "--usearch_global", q, "--db", reference, "--id", str(IDENTITY), "--query_cov", str(IN_REGION),
                        "--strand", "both", "--maxaccepts", "1", "--maxrejects", "0", "--minwordmatches", "0",
                        "--userout", hits, "--userfields", "query", "--quiet"], check=True)
        inside = len(set(text_of(hits).split()))
    if 2 * inside < len(tested):
        lengths = sorted(len(s) for _n, s in recs)
        insert = sorted(len(x) for x in text_of(reference).split("\n") if x and not x.startswith(">"))
        stop(f"{len(tested) - inside} of {len(tested)} sequences tested do not lie in {region}. Check --region. Half of your sequences "
             f"have {lengths[len(lengths) // 2]} nt or more, and {region} has {insert[0]} to {insert[-1]} nt without its primers.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--region", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seqtab")
    a = ap.parse_args()
    recs = read_queries(a.input)
    check_region(recs, a.region, a.regions)
    counts = text_of(a.seqtab) if a.seqtab else None      # read before anything is written, so a file can be replaced in its folder
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "queries.fasta"), "w") as fh:
        fh.writelines(f">{n}\n{s}\n" for n, s in recs)
    with open(os.path.join(a.out, "feat_region.tsv"), "w") as fh:
        fh.write("feat_id\tregion\n")
        fh.writelines(f"{n}\t{a.region}\n" for n, _s in recs)
    if counts is not None:
        with open(os.path.join(a.out, "seqtab.tsv"), "w") as fh:
            fh.write(counts)
    print(f"{len(recs)} sequences of {a.region}")


if __name__ == "__main__":
    main()
