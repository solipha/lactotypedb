#!/usr/bin/env python3
"""Planted-control calibration of de novo chimera detectors on one study's count table.

    python chimera_calibration.py --seqtab <counts.tsv> --inserts <reference V3-V4.fasta>
                                  --outdir <dir> [--trim-start 1] [--trim-end 6] [--vsearch PATH]

Writes control_design.tsv (every planted sequence) and control_verdicts_vsearch.tsv (one verdict per
planted sequence per detector), and prints sensitivity by substitution count and false positives by
planted abundance. chimera_calibration_dada2.R scores the dada2 tests on the same design.

Control samples are every 11th sample in sorted accession order, 40 samples. Each receives 20
negatives and 20 positives at 2, 6 or 20 reads, a range spanning the median read count of the
study's candidates. Negatives are real non-chimeric sequences, the reference's type-strain inserts
cut to the study's frame and drawn from those absent from the sample. Positives join two of the
sample's ten most abundant variants at a breakpoint drawn from 100 to 320 and carry 0, 1 or 2 random
substitutions, with size and substitution count cycling independently. Each side of the breakpoint
differs between the two parents at 8 or more positions. Draws use seed 100.

Each control sample is screened as a copy holding its real variants at their read counts plus its
planted controls. Detectors: vsearch --uchime_denovo, --uchime2_denovo and --uchime3_denovo at their
defaults, and --uchime_denovo at abskew 16.
"""
import argparse
import collections
import csv
import hashlib
import os
import random
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import paths  # noqa: E402

N_SAMPLES, STRIDE, PER_KIND = 40, 11, 20
SIZES = (2, 6, 20)
MIN_SEGMENT_DIFFS = 8
DETECTORS = {
    "uchime_denovo": ["--uchime_denovo", "{fa}"],
    "uchime_denovo_abskew16": ["--uchime_denovo", "{fa}", "--abskew", "16"],
    "uchime2_denovo": ["--uchime2_denovo", "{fa}"],
    "uchime3_denovo": ["--uchime3_denovo", "{fa}"],
}


def fid(s):
    return "f" + hashlib.sha256(s.encode()).hexdigest()[:16]


def read_seqtab(fp):
    per = collections.defaultdict(dict)
    with open(fp, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["sample"]][r["sequence"].upper()] = int(r["count"])
    return per


def design(per, inserts_fp, trim_start, trim_end, rng):
    lens = collections.Counter(len(s) for v in per.values() for s in v)
    frame = lens.most_common(1)[0][0]
    seqs, name = {}, None
    for line in open(inserts_fp):
        if line.startswith(">"):
            name = line[1:].strip()
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    uniq = {}
    for n in sorted(seqs):
        s = "".join(seqs[n]).upper()
        t = s[trim_start:len(s) - trim_end]
        if len(t) == frame and set(t) <= set("ACGT"):
            uniq.setdefault(t, n.split("|")[0])
    if not uniq:
        sys.exit(f"FATAL: no insert cut by --trim-start {trim_start} --trim-end {trim_end} has the "
                 f"study's modal length {frame}")
    refs = sorted((sp, t) for t, sp in uniq.items())
    print(f"study frame {frame} nt; {len(refs)} distinct type-strain inserts in that frame")
    rows = []
    for smp in sorted(per)[::STRIDE][:N_SAMPLES]:
        present = set(per[smp])
        pool = [x for x in refs if x[1] not in present]
        for k, (sp, t) in enumerate(rng.sample(pool, PER_KIND)):
            rows.append((smp, "neg_" + fid(t)[1:], t, SIZES[k % 3], "negative", 0, sp, "", ""))
        top = sorted(per[smp].items(), key=lambda kv: (-kv[1], kv[0]))[:10]
        made, tries, here = 0, 0, set()
        while made < PER_KIND and tries < 5000:
            tries += 1
            (A, _), (B, _) = rng.sample(top, 2)
            if len(A) != len(B):
                continue
            bp = rng.randint(100, 320)
            if (sum(1 for p, q in zip(A[:bp], B[:bp]) if p != q) < MIN_SEGMENT_DIFFS
                    or sum(1 for p, q in zip(A[bp:], B[bp:]) if p != q) < MIN_SEGMENT_DIFFS):
                continue
            c = list(A[:bp] + B[bp:])
            nsub = made % 3
            for pos in rng.sample(range(len(c)), nsub):
                c[pos] = rng.choice([b for b in "ACGT" if b != c[pos]])
            c = "".join(c)
            if c in present or c in (A, B) or c in here:
                continue
            here.add(c)
            rows.append((smp, "pos_" + fid(c)[1:], c, SIZES[(made // 3) % 3], "positive", nsub,
                         "", fid(A), fid(B)))
            made += 1
        if made < PER_KIND:
            print(f"  {smp}: {made} positive controls constructible from its top variants")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seqtab", required=True)
    ap.add_argument("--inserts", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--trim-start", type=int, default=1)
    ap.add_argument("--trim-end", type=int, default=6)
    ap.add_argument("--vsearch", default="vsearch")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    work = os.path.join(a.outdir, "work")
    os.makedirs(work, exist_ok=True)
    print(paths.check_vsearch(a.vsearch))

    per = read_seqtab(a.seqtab)
    rows = design(per, a.inserts, a.trim_start, a.trim_end, random.Random(100))
    with open(os.path.join(a.outdir, "control_design.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "planted_id", "sequence", "size", "kind", "n_substitutions",
                    "species", "parent_a", "parent_b"])
        w.writerows(rows)
    by_smp = collections.defaultdict(list)
    for r in rows:
        by_smp[r[0]].append(r)

    out = []
    for smp in sorted(by_smp):
        items = [(fid(s), s, n) for s, n in per[smp].items()]
        items += [(r[1], r[2], r[3]) for r in by_smp[smp]]
        ids = [i for i, _, _ in items]
        assert len(ids) == len(set(ids)), f"{smp}: duplicated sequence id"
        fa = os.path.join(work, f"{smp}.fasta")
        with open(fa, "w", newline="\n") as fh:
            for i, s, n in sorted(items, key=lambda t: (-t[2], t[0])):
                fh.write(f">{i};size={n}\n{s}\n")
        for name, args in DETECTORS.items():
            tsv = os.path.join(work, f"{smp}.{name}.tsv")
            cmd = [a.vsearch] + [x.format(fa=fa) for x in args] + [
                "--uchimeout", tsv, "--sizein", "--quiet", "--no_progress"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            if p.returncode != 0:
                sys.exit(f"FATAL: {' '.join(cmd)} exited {p.returncode}: {p.stderr[-400:]}")
            calls = {}
            for line in open(tsv):
                f = line.rstrip("\n").split("\t")
                calls[f[1].split(";")[0]] = f[-1]
            for r in by_smp[smp]:
                if r[1] not in calls:
                    sys.exit(f"FATAL: {name} returned no verdict for {r[1]} in {smp}")
                out.append((name, smp, r[1], r[4], r[3], r[5], calls[r[1]]))
    with open(os.path.join(a.outdir, "control_verdicts_vsearch.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["detector", "sample", "planted_id", "kind", "size", "n_substitutions", "verdict"])
        w.writerows(out)
    for name in DETECTORS:
        rs = [r for r in out if r[0] == name]
        pos = [r for r in rs if r[3] == "positive"]
        neg = [r for r in rs if r[3] == "negative"]
        sens = "  ".join(f"{k}:{sum(1 for r in pos if r[5] == k and r[6] == 'Y')}/"
                         f"{sum(1 for r in pos if r[5] == k)}" for k in (0, 1, 2))
        fp = "  ".join(f"{k}:{sum(1 for r in neg if r[4] == k and r[6] == 'Y')}/"
                       f"{sum(1 for r in neg if r[4] == k)}" for k in SIZES)
        print(f"{name:24s} called chimeric by substitutions {sens}   negatives called by size {fp}")


if __name__ == "__main__":
    main()
