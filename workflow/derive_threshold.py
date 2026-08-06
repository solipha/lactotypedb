#!/usr/bin/env python
"""Family-tuned species boundary by Kim 2014's F-score method.

Input is the (16S %id, ANI) calibration table that run_stackebrandt_seeds.sh writes, one row per
aligned 16S-copy pair, carrying the copy-pair 16S %id and the genome-pair ANI. The labelling
follows Kim 2014's calibration, which uses ANI alone and no dDDH.

A pair is labelled same-species when ANI >= 95 (Kim 2014; Goris 2007; Jain 2018, the 95%
whole-genome boundary), and different-species otherwise. An absent ANI means fastANI fell below
its detection floor of roughly 76-80%, which right-censors the value. A censored pair is labelled
different-species. It is neither dropped nor entered as a low number, because either would move
the boundary the sweep finds. Unordered pairs are canonicalised before counting, so a pair
appearing in both orders contributes one observation.

The sweep steps the 16S %id cut across its range and takes the cut maximising the F-score that
separates the two labels, which is Kim's method and yields the family-tuned tau. The result is
compared against Kim's cross-taxon 0.9865. Agreement validates the derivation on this family, and
a deviation is a family-specific finding.

The boundary is derived from the labelled pairs. Taking a percentile of the 16S identity
distribution instead would fit the geometry of the metric rather than the species boundary.
"""
import argparse
import collections


def load_pairs(fp):
    """Yield (pctid, ani_or_None) per canonical 16S-copy pair (deduplicated)."""
    seen = set()
    with open(fp) as f:
        header = f.readline().rstrip("\n").split("\t")
        qi, si = header.index("query_seqid"), header.index("subject_seqid")
        pi, ai = header.index("pctid"), header.index("ani")
        for line in f:
            v = line.rstrip("\n").split("\t")
            if len(v) <= max(qi, si, pi, ai):
                continue
            key = tuple(sorted((v[qi], v[si])))       # canonical unordered pair, counted once
            if key in seen:
                continue
            seen.add(key)
            pct = float(v[pi])
            ani = float(v[ai]) if v[ai] not in ("", "NA") else None   # None = censored, not zero
            yield pct, ani


def label_same(ani, ani_boundary):
    # None (below fastANI floor) => different; else compare to the ANI species boundary
    return (ani is not None) and (ani >= ani_boundary)


def fscore_sweep(pairs, ani_boundary=95.0, lo=90.0, hi=100.0, step=0.05):
    labels = [(pct, label_same(ani, ani_boundary)) for pct, ani in pairs]
    n_same = sum(1 for _, s in labels if s)
    n_diff = len(labels) - n_same
    best = None
    t = lo
    rows = []
    while t <= hi + 1e-9:
        tp = sum(1 for pct, s in labels if s and pct >= t)
        fp = sum(1 for pct, s in labels if (not s) and pct >= t)
        fn = n_same - tp
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        rec = tp / (tp + fn) if (tp + fn) else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        rows.append((round(t, 2), f1, prec, rec, tp, fp, fn))
        if best is None or f1 > best[1]:
            best = (round(t, 2), f1, prec, rec, tp, fp, fn)
        t += step
    return best, rows, n_same, n_diff


def main():
    p = argparse.ArgumentParser()
    p.add_argument("calibration_tsv")
    p.add_argument("--ani_boundary", type=float, default=95.0)
    p.add_argument("--out")
    args = p.parse_args()
    pairs = list(load_pairs(args.calibration_tsv))
    print(f"canonical 16S pairs: {len(pairs)}")
    for anib in sorted({args.ani_boundary, 95.0, 96.0}):
        best, rows, n_same, n_diff = fscore_sweep(pairs, ani_boundary=anib)
        t, f1, prec, rec, tp, fp, fn = best
        print(f"ANI boundary {anib:.0f}%: same={n_same} diff={n_diff}  "
              f"-> tau={t:.2f}% (F1={f1:.4f}, P={prec:.3f}, R={rec:.3f})  vs Kim 98.65%")
        if args.out and anib == args.ani_boundary:
            with open(args.out, "w") as fo:
                fo.write("pctid_cut\tf1\tprecision\trecall\ttp\tfp\tfn\n")
                for row in rows:
                    fo.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
