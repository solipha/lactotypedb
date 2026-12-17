#!/usr/bin/env python
"""Two measurements from one vsearch run, replicating unassigner's own search exactly.

    python probe_vsearch.py <queries_fasta> <ref_fasta> <out_dir>

MEASUREMENT 1, the row-validation question. unassigner's patched `HitExtender._rows_are_trustworthy`
verifies vsearch's serialised alignment rows against the true sequences and realigns with parasail
whenever they disagree. The patch comment records that under vsearch 2.30.1 "essentially no row
survives both checks". The installed vsearch is 2.31.0. The patch is correct either way, because it
verifies rather than assumes, but WHICH PATH RUNS is a property of the tool version and is exactly
a property that must be measured rather than inherited. This applies the same three tests
the patch applies, to the same rows, and counts the verdicts.

MEASUREMENT 2, the empty-set question. For every query, the identity of its best hit in the
reference. An empty compatible set can arise two ways: the query really is far from every described
species, or the query is close to one and a handful of differences pushed it over the rule-out
boundary. Those have different best-hit identity distributions, and the distributions decide it.

Search parameters are unassigner's own, from algorithm.py: min_id 0.9, maxaccepts 0, iddef 2.
"""
import argparse
import collections
import os
import subprocess
import sys

FIELDS = ("query target id2 alnlen mism gaps qilo qihi tilo tihi qs ts qrow trow").split()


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


def rows_are_trustworthy(qrow, trow, qseq, sseq):
    """The patch's three tests, applied verbatim to the same inputs."""
    if len(qrow) != len(trow):
        return "unequal_length"
    if qrow.replace("-", "") not in qseq:
        return "qrow_not_in_query"
    if trow.replace("-", "") not in sseq:
        return "trow_not_in_reference"
    return "trustworthy"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("queries_fasta")
    p.add_argument("ref_fasta")
    p.add_argument("out_dir")
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    udb = os.path.splitext(args.ref_fasta)[0] + ".udb"
    if not os.path.exists(udb):
        sys.exit(f"FATAL: {udb} absent. Refusing to build it: that would write into the deposit.")

    ver = subprocess.run(["vsearch", "--version"], capture_output=True, text=True)
    print("vsearch:", (ver.stderr or ver.stdout).splitlines()[0])

    hits_fp = os.path.join(args.out_dir, "vsearch_hits.tsv")
    cmd = ["vsearch", "--usearch_global", args.queries_fasta, "--db", udb,
           "--iddef", "2", "--id", "0.9", "--maxaccepts", "0",
           "--userout", hits_fp, "--userfields", "+".join(FIELDS)]
    print("cmd:", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:                       # never assume a subprocess succeeded
        sys.exit(f"FATAL: vsearch exited {r.returncode}\n{r.stderr[-2000:]}")

    qseqs = read_fasta(args.queries_fasta)
    rseqs = read_fasta(args.ref_fasta)
    print(f"queries {len(qseqs)}, reference records {len(rseqs)}")

    verdicts = collections.Counter()
    best = {}
    n_hits = 0
    missing_ref = collections.Counter()
    with open(hits_fp) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) != len(FIELDS):
                sys.exit(f"FATAL: expected {len(FIELDS)} fields, got {len(f)}")
            h = dict(zip(FIELDS, f))
            n_hits += 1
            q, t = h["query"], h["target"]
            qs, ss = qseqs.get(q), rseqs.get(t)
            if qs is None or ss is None:
                missing_ref[t if ss is None else q] += 1
                continue
            verdicts[rows_are_trustworthy(h["qrow"], h["trow"], qs, ss)] += 1
            idv = float(h["id2"])
            if q not in best or idv > best[q][0]:
                best[q] = (idv, t)

    print(f"\nhits parsed: {n_hits}")
    if missing_ref:
        print(f"WARNING: {sum(missing_ref.values())} hits named a sequence absent from the FASTA")

    print("\n=== MEASUREMENT 1: vsearch aligned-row verdicts (the row-validation tests) ===")
    tot = sum(verdicts.values())
    for k, v in verdicts.most_common():
        print(f"  {k:24s} {v:8d}  {100*v/tot:6.2f}%")
    trust = verdicts["trustworthy"]
    print(f"\n  rows usable as-is : {trust} of {tot} ({100*trust/tot:.2f}%)")
    print(f"  rows forcing realignment: {tot-trust} ({100*(tot-trust)/tot:.2f}%)")

    out = os.path.join(args.out_dir, "best_hit_identity.tsv")
    with open(out, "w", newline="\n") as fh:
        fh.write("query_id\tbest_identity\tbest_target\n")
        for q in sorted(qseqs):                 # sorted, and every query present
            if q in best:
                fh.write(f"{q}\t{best[q][0]:.4f}\t{best[q][1]}\n")
            else:
                fh.write(f"{q}\t\tNO_HIT_ABOVE_0.9\n")
    n_nohit = len(qseqs) - len(best)
    print(f"\n=== MEASUREMENT 2 ===")
    print(f"  queries with a hit above the 90% identity threshold: {len(best)}")
    print(f"  queries with NO hit above it                       : {n_nohit}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
