#!/usr/bin/env python3
"""vsearch's de novo chimera tests on one study's count table, one row per variant.

    python chimera_tests_vsearch.py --seqtab <counts.tsv> --out <variants.tsv> [--vsearch PATH]

Runs --uchime_denovo at its default abundance skew of 2 and again at 16, and --uchime3_denovo at its
defaults, on each sample, every variant carrying its read count in that sample, and each test again
on the summed table. Writes, per variant, the samples it occurs in, the samples calling it chimeric
and borderline under each per-sample test, and the pooled verdicts. Read by
candidates_by_chimera_test.py and chimera_crosscheck_silva.py.
"""
import argparse
import collections
import csv
import hashlib
import os
import subprocess
import sys
import tempfile

# Each test's name and its vsearch arguments. uchime_denovo_abskew16 is UCHIME v1 at the abundance
# skew uchime3_denovo applies, so the effect of the skew is read apart from that of the algorithm.
TESTS = {
    "uchime_denovo": ["--uchime_denovo"],
    "uchime3_denovo": ["--uchime3_denovo"],
    "uchime_denovo_abskew16": ["--uchime_denovo", "--abskew", "16"],
}


def vid(seq):
    """The label pipeline/chimera_screen.py gives a sequence. uchime_denovo breaks ties in
    abundance by label, so both scripts label each variant this way and return the same
    per-sample verdicts."""
    return "v" + hashlib.sha256(seq.encode()).hexdigest()[:16]


def run(vs, mode, items, d, tag):
    fa, tsv = os.path.join(d, f"{tag}.fasta"), os.path.join(d, f"{tag}.{mode}.tsv")
    label = {s: vid(s) for s, _ in items}
    back = {v: s for s, v in label.items()}
    with open(fa, "w", newline="\n") as fh:
        for s, n in sorted(items, key=lambda t: (-t[1], label[t[0]])):
            fh.write(f">{label[s]};size={n}\n{s}\n")
    p = subprocess.run([vs, TESTS[mode][0], fa] + TESTS[mode][1:] + ["--uchimeout", tsv, "--sizein",
                       "--quiet", "--no_progress"], capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"FATAL: vsearch {mode} exited {p.returncode}: {p.stderr[-300:]}")
    calls = {}
    for line in open(tsv):
        f = line.rstrip("\n").split("\t")
        calls[back[f[1].split(";")[0]]] = f[-1]
    if len(calls) != len(items):
        sys.exit(f"FATAL: {mode} on {tag} returned {len(calls)} verdicts for {len(items)} sequences")
    return calls


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seqtab", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--vsearch", default="vsearch")
    a = ap.parse_args()
    per = collections.defaultdict(dict)
    with open(a.seqtab, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["sample"]][r["sequence"].upper()] = int(r["count"])
    tally = {m: collections.defaultdict(collections.Counter) for m in TESTS}
    total = collections.Counter()
    with tempfile.TemporaryDirectory() as d:
        for smp in sorted(per):
            items = list(per[smp].items())
            for s, n in items:
                total[s] += n
            for m in TESTS:
                for s, v in run(a.vsearch, m, items, d, "s").items():
                    tally[m][s][v] += 1
        pooled = {m: run(a.vsearch, m, list(total.items()), d, "pooled") for m in TESTS}
    with open(a.out, "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sequence", "total_reads", "n_samples", "uchime_denovo_Y", "uchime_denovo_border",
                    "uchime3_denovo_Y", "uchime3_denovo_border", "pooled_uchime_denovo",
                    "pooled_uchime3_denovo", "uchime_denovo_abskew16_Y", "uchime_denovo_abskew16_border",
                    "pooled_uchime_denovo_abskew16"])
        for s in sorted(total):
            u, u3 = tally["uchime_denovo"][s], tally["uchime3_denovo"][s]
            u16 = tally["uchime_denovo_abskew16"][s]
            if sum(u3.values()) != sum(u.values()) or sum(u16.values()) != sum(u.values()):
                sys.exit(f"FATAL: the tests saw {s[:20]}... in different numbers of samples")
            w.writerow([s, total[s], sum(u.values()), u["Y"], u["?"], u3["Y"], u3["?"],
                        pooled["uchime_denovo"][s], pooled["uchime3_denovo"][s], u16["Y"], u16["?"],
                        pooled["uchime_denovo_abskew16"][s]])
    print(f"variants {len(total)} in {len(per)} samples -> {a.out}")


if __name__ == "__main__":
    main()
