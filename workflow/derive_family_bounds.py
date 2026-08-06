#!/usr/bin/env python3
"""Family- and genus-rank 16S bounds measured on Lactobacillaceae rather than borrowed from all
bacteria.

Why. Yarza 2014 (family 86.5%, genus 94.5%) and Hackmann 2025 (family 80.1-94.1%, genus
90.1-99.0%) are pan-bacterial. Hackmann's bands come from 18,904 bacterial type strains spanning
every phylum, and both are calibrated on full-length 16S of cultured isolates, for the purpose of
describing a new taxon. Neither was built to screen a 253 nt amplicon read, and Hackmann's own
headline is that the rank bands overlap, so no single pan-bacterial cut exists to borrow. Taking
one anyway converts a band into a threshold, which is the error this rebuild removes.

What this does instead. Hackmann's method, restricted to this one family:
  - the within-family identity floor: how dissimilar can two Lactobacillaceae type strains be?
  - the within-genus floor, per genus.
  - the nearest-sister ceiling: how similar can a Lactobacillales outside the family get?
Where the within-family floor sits above the sister ceiling, a clean family boundary exists for
this family even though none exists pan-bacterially, and its value is measured rather than assumed.
Where the two overlap, the gate is inherently fuzzy and the measured overlap is reported. That is
the result the species-rank F-score derivation also gave (F1 0.7312, no threshold demarcating
species here).

This follows derive_threshold.py, which applies Kim 2014's F-score method to this family at species
rank. Applying a published method to one taxon is what Yarza and Hackmann each did, at a scope that
fits the question.

The out-of-family reference is SILVA v138.2 (the dada2 training set), whose headers carry
Kingdom;Phylum;Class;Order;Family;Genus. It is restricted to Lactobacillales, so the comparison runs
against sister families, which are the nearest plausible confusers, rather than against distant
phyla that any gate would separate.

Rank. Everything here is measured on full-length 16S, which is what the bounds are defined on.
Applying them to a read requires the read's projected full-length identity (see genus_layer.py)
rather than its region identity.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import os
import statistics
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_canonical_species as canon  # noqa: E402

SILVA = os.path.expanduser("~/databases/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz")
OUT_DIR = os.path.join(canon.ROOT, "outputs", "classifier", "threshold")
ORDER = "Lactobacillales"
FAMILY = "Lactobacillaceae"


def read_fasta(fp):
    acc, buf = None, []
    op = gzip.open if fp.endswith(".gz") else open
    with op(fp, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if acc:
                    yield acc, "".join(buf)
                acc, buf = line[1:].rstrip("\n"), []
            else:
                buf.append(line.strip())
    if acc:
        yield acc, "".join(buf)


def vsearch_allpairs(fasta, out_tsv, min_id="0.50"):
    """Every pair, gap-inclusive identity (iddef 1). No qrow/trow requested, so vsearch's
    regression #618 cannot reach this."""
    subprocess.run(["vsearch", "--allpairs_global", fasta, "--id", min_id, "--iddef", "1",
                    "--userout", out_tsv, "--userfields", "query+target+id",
                    "--acceptall"], check=True, stderr=subprocess.DEVNULL)


def vsearch_search(query, db, out_tsv, threads="8"):
    subprocess.run(["vsearch", "--usearch_global", query, "--db", db, "--id", "0.50",
                    "--iddef", "1", "--maxaccepts", "0", "--maxrejects", "0", "--strand", "both",
                    "--threads", threads, "--userout", out_tsv,
                    "--userfields", "query+target+id"], check=True, stderr=subprocess.DEVNULL)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--silva", default=SILVA)
    p.add_argument("--out_dir", default=OUT_DIR)
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    labels = canon.canonical_labels()                       # accession -> species binomial
    genus_of = {a: s.split()[0] for a, s in labels.items()}

    # ---- 1. the family's own type strains --------------------------------------------------
    ref = canon.REF
    n_ref = sum(1 for _ in read_fasta(ref))
    print(f"  Lactobacillaceae type strains : {n_ref}")

    # ---- 2. SILVA: sister families in the same ORDER ---------------------------------------
    sisters = collections.Counter()
    sis_fp = os.path.join(args.out_dir, "_sisters.fasta")
    with open(sis_fp, "w") as out:
        for hdr, seq in read_fasta(args.silva):
            t = hdr.split(";")
            if len(t) < 5:
                continue
            order, family = t[3], t[4]
            if order != ORDER or family == FAMILY or not family:
                continue
            sisters[family] += 1
            out.write(f">{family}|{sisters[family]}\n{seq}\n")
    print(f"  sister-family sequences ({ORDER}, excluding {FAMILY}): {sum(sisters.values())}")
    for f, n in sisters.most_common():
        print(f"    {f:24s} {n}")

    # ---- 3. WITHIN-family / WITHIN-genus identity -------------------------------------------
    pairs_fp = os.path.join(args.out_dir, "_within.tsv")
    print("\n  measuring WITHIN-family pairwise identity (all pairs of our type strains) ...")
    vsearch_allpairs(ref, pairs_fp)
    within_family, within_genus = [], collections.defaultdict(list)
    with open(pairs_fp) as f:
        for line in f:
            q, t, idv = line.rstrip("\n").split("\t")
            q, t = q.split()[0], t.split()[0]
            v = float(idv)
            within_family.append(v)
            if genus_of.get(q) and genus_of.get(q) == genus_of.get(t):
                within_genus[genus_of[q]].append(v)

    # ---- 4. BETWEEN-family: how close does the nearest sister get? --------------------------
    print("  measuring nearest-sister identity (type strains vs sister families) ...")
    bet_fp = os.path.join(args.out_dir, "_between.tsv")
    vsearch_search(ref, sis_fp, bet_fp)
    best_sister = {}
    by_family = collections.defaultdict(list)
    with open(bet_fp) as f:
        for line in f:
            q, t, idv = line.rstrip("\n").split("\t")
            q = q.split()[0]
            fam = t.split("|")[0]
            v = float(idv)
            by_family[fam].append(v)
            if q not in best_sister or v > best_sister[q]:
                best_sister[q] = v

    # ---- 5. the comparison -------------------------------------------------------------------
    def pct(xs, q):
        xs = sorted(xs)
        return xs[max(0, min(len(xs) - 1, int(q * len(xs))))] if xs else float("nan")

    print()
    print("  === WITHIN Lactobacillaceae (full-length, all type-strain pairs) ===")
    print(f"    pairs             : {len(within_family):,}")
    print(f"    min / P5 / median : {min(within_family):.2f} / {pct(within_family,0.05):.2f} / "
          f"{statistics.median(within_family):.2f}")
    print()
    print("  === nearest sister family (max identity reached, per sister) ===")
    for fam, vals in sorted(by_family.items(), key=lambda kv: -max(kv[1])):
        print(f"    {fam:24s} n={len(vals):6d}  max={max(vals):.2f}  P95={pct(vals,0.95):.2f}")
    if best_sister:
        bs = list(best_sister.values())
        print(f"    ANY sister, per type strain: max={max(bs):.2f}  median={statistics.median(bs):.2f}")
    print()
    print("  === within-genus floors (genera with >=3 type strains) ===")
    rows = []
    for g, vals in sorted(within_genus.items()):
        n_sp = len({labels[a] for a in labels if genus_of[a] == g})
        if n_sp >= 3 and vals:
            rows.append((g, n_sp, min(vals), pct(vals, 0.05)))
    for g, n_sp, mn, p5 in sorted(rows, key=lambda r: r[2])[:10]:
        print(f"    {g:26s} species={n_sp:3d}  min={mn:.2f}  P5={p5:.2f}")
    if rows:
        mins = [r[2] for r in rows]
        print(f"    -> across {len(rows)} genera: lowest within-genus min = {min(mins):.2f}, "
              f"median = {statistics.median(mins):.2f}")

    # ---- 6. the verdict ----------------------------------------------------------------------
    fam_floor = min(within_family)
    sis_ceiling = max(best_sister.values()) if best_sister else float("nan")
    print()
    print("  === VERDICT ===")
    print(f"    within-family FLOOR (min pair) : {fam_floor:.2f}%")
    print(f"    sister-family CEILING (max hit): {sis_ceiling:.2f}%")
    if fam_floor > sis_ceiling:
        print(f"    SEPARATED by {fam_floor - sis_ceiling:.2f} points: a family boundary EXISTS for")
        print(f"    Lactobacillaceae, measured. Any cut in ({sis_ceiling:.2f}, {fam_floor:.2f}) separates")
        print( "    our family from its nearest sisters on full-length 16S.")
    else:
        print(f"    OVERLAP of {sis_ceiling - fam_floor:.2f} points: no cut separates Lactobacillaceae")
        print( "    from its nearest sisters on 16S alone, so no identity value can serve as a")
        print( "    membership TEST for this family. That is what Hackmann's overlapping bands and")
        print( "    Edgar's V4 twilight zone predict. It does not bear on 86.5% in the role the")
        print( "    workflow gives it, a reporting boundary applied below step 1's family verdict.")

    with open(os.path.join(args.out_dir, "family_bounds.tsv"), "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["quantity", "value", "n", "note"])
        w.writerow(["within_family_min", f"{fam_floor:.4f}", len(within_family), "all type-strain pairs, iddef 1"])
        w.writerow(["within_family_p5", f"{pct(within_family,0.05):.4f}", len(within_family), ""])
        w.writerow(["sister_ceiling_max", f"{sis_ceiling:.4f}", len(best_sister), f"vs {ORDER} minus {FAMILY}, SILVA v138.2"])
        for fam, vals in sorted(by_family.items()):
            w.writerow([f"sister_max::{fam}", f"{max(vals):.4f}", len(vals), ""])
    print(f"\n  wrote {os.path.join(args.out_dir, 'family_bounds.tsv')}")


if __name__ == "__main__":
    main()
