#!/usr/bin/env python
"""In-silico extraction of an amplicon region from full-length 16S using unassigner's
own `trimragged` (Tanes 2024 s0003: "extract different regions from the full length 16S
rRNA gene ... Only one primer is accepted at a time, so the user needs to run the
software twice"). We do exactly that:

  1. forward primer, default (trim_left): drop 5' end up to and including the primer;
  2. reverse primer with --reverse_complement_query --trim_right: the reverse primer
     binds the antisense strand, so its site on the sense 16S is its reverse
     complement; trim it and everything 3'.

The result is the primer-flanked insert an amplicon study of that region would sequence
(primers removed). Primers are literature-grounded in src/primers.tsv. This is running the
Bittinger tool, not a reimplementation. Sequences where a primer site cannot be located
(even via trimragged's alignment stage) are dropped -- an amplicon study would miss them
too -- and the per-region coverage is reported.

Extensible to ANY amplicon study: add a row to src/primers.tsv with that study's primers.
"""
import argparse
import csv
import os
import subprocess

import paths


def n_seqs(fp):
    if not os.path.exists(fp):
        return 0
    return sum(1 for line in open(fp) if line.startswith(">"))


def trimragged(primer, in_fp, out_fp, stats_fp, trim_right=False, revcomp=False,
               max_mismatch=1, min_partial=10, cores=8, min_len=1):
    cmd = ["trimragged", primer,
           "--input_file", in_fp,
           "--trimmed_output_file", out_fp,
           "--stats_output_file", stats_fp,
           "--max_mismatch", str(max_mismatch),
           "--min_partial", str(min_partial),
           "--cores", str(cores),
           "--min_trimmed_length", str(min_len)]
    if revcomp:
        cmd.append("--reverse_complement_query")
    if trim_right:
        cmd.append("--trim_right")
    subprocess.run(cmd, check=True, stderr=subprocess.DEVNULL)


def settle_order(in_fp, out_fp, stats_fp):
    """Put the records trimragged placed by alignment in the order of its input. It writes the other
    records in input order, matching stage by matching stage, and the aligned ones last, in an order
    that changes from run to run."""
    rank = {h[1:].split()[0]: i for i, h in enumerate(x for x in open(in_fp) if x.startswith(">"))}
    rows = [x.split("\t") for x in open(stats_fp)]
    rows = ([r for r in rows if r[1] != "Alignment"]
            + sorted((r for r in rows if r[1] == "Alignment"), key=lambda r: rank[r[0].split()[0]]))
    with open(stats_fp, "w") as fh:
        fh.writelines("\t".join(r) for r in rows)
    place = {r[0].split()[0]: i for i, r in enumerate(rows)}
    recs = []
    for line in open(out_fp):
        if line.startswith(">"):
            recs.append([line])
        else:
            recs[-1].append(line)
    recs.sort(key=lambda r: place[r[0][1:].split()[0]])
    with open(out_fp, "w") as fh:
        fh.writelines(x for r in recs for x in r)


def extract(region, fwd, rev, in_fp, out_dir, cores=8, min_len=50):
    os.makedirs(out_dir, exist_ok=True)
    step1 = os.path.join(out_dir, f"{region}_step1.fasta")
    region_fp = os.path.join(out_dir, f"{region}.fasta")
    trimragged(fwd, in_fp, step1, os.path.join(out_dir, f"{region}_fwd_stats.tsv"),
               trim_right=False, revcomp=False, cores=cores, min_len=1)
    settle_order(in_fp, step1, os.path.join(out_dir, f"{region}_fwd_stats.tsv"))
    trimragged(rev, step1, region_fp, os.path.join(out_dir, f"{region}_rev_stats.tsv"),
               trim_right=True, revcomp=True, cores=cores, min_len=min_len)
    settle_order(step1, region_fp, os.path.join(out_dir, f"{region}_rev_stats.tsv"))
    n_in = n_seqs(in_fp)
    n_fwd = n_seqs(step1)
    n_out = n_seqs(region_fp)
    ls = _lengths(region_fp)
    med = ls[len(ls) // 2] if ls else 0
    print(f"  {region}: in={n_in} after_fwd={n_fwd} after_rev(coverage)={n_out} "
          f"({n_out}/{n_in}={n_out/n_in:.3f})  insert_len median={med} "
          f"min={ls[0] if ls else 0} max={ls[-1] if ls else 0}")
    return region_fp, n_out


def _lengths(fp):
    lens, cur = [], 0
    for line in open(fp):
        if line.startswith(">"):
            if cur:
                lens.append(cur)
            cur = 0
        else:
            cur += len(line.strip())
    if cur:
        lens.append(cur)
    return sorted(lens)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--primers", default=os.path.join(paths.REPO, "src", "primers.tsv"))
    p.add_argument("--input", required=True, help="full-length 16S FASTA")
    p.add_argument("--out_dir", required=True)
    p.add_argument("--regions", nargs="*", help="subset of regions (default: all in primers.tsv)")
    p.add_argument("--cores", type=int, default=8)
    args = p.parse_args()

    with open(args.primers) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if args.regions:
        rows = [r for r in rows if r["region"] in args.regions]
    print(f"extracting {len(rows)} region(s) from {args.input}")
    for r in rows:
        extract(r["region"], r["fwd_primer"], r["rev_primer"], args.input,
                args.out_dir, cores=args.cores)


if __name__ == "__main__":
    main()
