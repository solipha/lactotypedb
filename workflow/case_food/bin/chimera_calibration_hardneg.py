#!/usr/bin/env python3
"""False chimera calls on real near-parent sequences: rrn operons of the sample's own leading genus.

    python chimera_calibration_hardneg.py --seqtab <counts.tsv> --queries <queries.fasta>
        --rrn-inserts <V3-V4 inserts of workflow/refs/multicopy_rrn.fasta>
        --reference-inserts <outputs/<version>/regions/reference/V3-V4.fasta> --outdir <dir>
        [--trim-start 1] [--trim-end 6] [--vsearch PATH]

The negatives of chimera_calibration.py are type-strain inserts whose sequence the sample does not
hold, most of them more than 10 differences from every variant of their sample. The real variants
most at risk of a false chimera call sit a few differences from an abundant parent. Here each
sample's leading in-family genus is the genus of the reference insert nearest the sample's most
abundant query, and every distinct V3-V4
insert of an rrn copy from a type genome of that genus, cut to the study's frame and absent from the
sample, is planted at 2, 6 and 20 reads. Each size is planted in its own copy of the sample, so no
planted sequence is twice the abundance of another and none can act as another's parent. Samples are
every 11th in sorted accession order, 40 samples, as in chimera_calibration.py.

Cut the rrn inserts with `python workflow/extract_region.py --input workflow/refs/multicopy_rrn.fasta
--out_dir <dir> --regions V3-V4`.

Writes hardneg_verdicts.tsv, one row per planted sequence per size, and prints the counts of Y and
borderline verdicts, with the number of planted sequences within 10 differences of one of the
sample's ten most abundant variants.
"""
import argparse
import collections
import csv
import hashlib
import os
import subprocess
import sys

N_SAMPLES, STRIDE, SIZES = 40, 11, (2, 6, 20)


def fid(s):
    return "f" + hashlib.sha256(s.encode()).hexdigest()[:16]


def fasta(fp):
    out, name = [], None
    for line in open(fp):
        if line.startswith(">"):
            name = line[1:].strip()
            out.append([name, ""])
        elif name is not None:
            out[-1][1] += line.strip().upper()
    return out


def genus_of(header):
    # "<locus>|<assembly> <Genus> <epithet>..." for rrn inserts; "<Genus>_<epithet>|..." or
    # "<acc>\t<Genus> <epithet>" style for reference inserts. The genus is the first capitalised token.
    for tok in header.replace("|", " ").replace("_", " ").replace("\t", " ").split():
        if tok[:1].isupper() and tok[1:].islower() and len(tok) > 3:
            return tok
    return ""


def diffs(a, b):
    return sum(1 for p, q in zip(a, b) if p != q) + abs(len(a) - len(b))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seqtab", required=True)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--rrn-inserts", required=True)
    ap.add_argument("--reference-inserts", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--trim-start", type=int, default=1)
    ap.add_argument("--trim-end", type=int, default=6)
    ap.add_argument("--vsearch", default="vsearch")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    work = os.path.join(a.outdir, "work")
    os.makedirs(work, exist_ok=True)

    per = collections.defaultdict(dict)
    with open(a.seqtab, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["sample"]][r["sequence"].upper()] = int(r["count"])
    inq = {s for _, s in fasta(a.queries)}
    frame = collections.Counter(len(s) for v in per.values() for s in v).most_common(1)[0][0]
    cut = lambda s: s[a.trim_start:len(s) - a.trim_end]
    rrn = collections.defaultdict(set)
    for h, s in fasta(a.rrn_inserts):
        c = cut(s)
        if len(c) == frame and set(c) <= set("ACGT"):
            rrn[genus_of(h.split("|", 1)[1] if "|" in h else h)].add(c)
    ref = [(genus_of(h), cut(s)) for h, s in fasta(a.reference_inserts)]
    print(f"frame {frame} nt; rrn inserts in frame for {len(rrn)} genera, "
          f"{sum(len(v) for v in rrn.values())} distinct")

    out = []
    for smp in sorted(per)[::STRIDE][:N_SAMPLES]:
        lead = max((x for x in per[smp].items() if x[0] in inq), key=lambda kv: (kv[1], kv[0]),
                   default=None)
        if lead is None:
            continue
        g = min(ref, key=lambda r: (diffs(r[1], lead[0]), r[0]))[0]
        top = [s for s, _ in sorted(per[smp].items(), key=lambda kv: (-kv[1], kv[0]))[:10]]
        plants = sorted(c for c in rrn.get(g, ()) if c not in per[smp])
        if not plants:
            continue
        for size in SIZES:
            items = [(fid(s), s, n) for s, n in per[smp].items()]
            items += [(f"hn{k}", c, size) for k, c in enumerate(plants)]
            fa = os.path.join(work, f"{smp}_{size}.fasta")
            with open(fa, "w", newline="\n") as fh:
                for i, s, n in sorted(items, key=lambda t: (-t[2], t[0])):
                    fh.write(f">{i};size={n}\n{s}\n")
            tsv = os.path.join(work, f"{smp}_{size}.uchime.tsv")
            p = subprocess.run([a.vsearch, "--uchime_denovo", fa, "--uchimeout", tsv, "--sizein",
                                "--quiet", "--no_progress"], capture_output=True, text=True)
            if p.returncode != 0:
                sys.exit(f"FATAL: vsearch exited {p.returncode} on {fa}: {p.stderr[-300:]}")
            calls = {}
            for line in open(tsv):
                f = line.rstrip("\n").split("\t")
                calls[f[1].split(";")[0]] = f[-1]
            for k, c in enumerate(plants):
                if f"hn{k}" not in calls:
                    sys.exit(f"FATAL: no verdict for planted hn{k} in {fa}")
                near = min(diffs(c, t) for t in top)
                out.append((smp, g, size, fid(c), near, calls[f"hn{k}"]))
    with open(os.path.join(a.outdir, "hardneg_verdicts.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "leading_genus", "size", "planted", "differences_to_nearest_top10",
                    "verdict"])
        w.writerows(out)
    n = len(out)
    print(f"samples {len({r[0] for r in out})}; genera {sorted({r[1] for r in out})}; "
          f"plantings {n}; distinct planted sequences {len({r[3] for r in out})}")
    print(f"called chimeric (Y) {sum(1 for r in out if r[5] == 'Y')} of {n}; borderline "
          f"{sum(1 for r in out if r[5] == '?')} of {n}; plantings within 10 differences of a top-10 "
          f"variant {sum(1 for r in out if r[4] <= 10)}")


if __name__ == "__main__":
    main()
