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
(primers removed). Primers are literature-grounded in primers.tsv. This is running the
Bittinger tool, not a reimplementation. Sequences where a primer site cannot be located
(even via trimragged's alignment stage) are dropped -- an amplicon study would miss them
too -- and the per-region coverage is reported.

Extensible to ANY amplicon study: add a row to primers.tsv with that study's primers.
"""
import argparse
import csv
import os
import subprocess
import sys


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


def extract(region, fwd, rev, in_fp, out_dir, cores=8, min_len=50):
    os.makedirs(out_dir, exist_ok=True)
    step1 = os.path.join(out_dir, f"{region}_step1.fasta")
    region_fp = os.path.join(out_dir, f"{region}.fasta")
    trimragged(fwd, in_fp, step1, os.path.join(out_dir, f"{region}_fwd_stats.tsv"),
               trim_right=False, revcomp=False, cores=cores, min_len=1)
    trimragged(rev, step1, region_fp, os.path.join(out_dir, f"{region}_rev_stats.tsv"),
               trim_right=True, revcomp=True, cores=cores, min_len=min_len)
    n_in = n_seqs(in_fp)
    n_fwd = n_seqs(step1)
    n_out = n_seqs(region_fp)
    lens = sorted(len("".join(l.strip() for l in _seq_lines(region_fp)))
                  for _ in [0]) if n_out else []
    # length stats
    ls = _lengths(region_fp)
    med = ls[len(ls) // 2] if ls else 0
    print(f"  {region}: in={n_in} after_fwd={n_fwd} after_rev(coverage)={n_out} "
          f"({n_out}/{n_in}={n_out/n_in:.3f})  insert_len median={med} "
          f"min={ls[0] if ls else 0} max={ls[-1] if ls else 0}")
    return region_fp, n_out


def _seq_lines(fp):
    for line in open(fp):
        if not line.startswith(">"):
            yield line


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
    p.add_argument("--primers", default=os.path.join(os.path.dirname(__file__), "primers.tsv"))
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
