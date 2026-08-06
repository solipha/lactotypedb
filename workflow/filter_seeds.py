#!/usr/bin/env python
"""Filter stackebrandtcurves seeds against the genome quarantine.

A genome whose 16S was contaminated must not anchor a calibration curve (its 16S query is
untrustworthy, and the whole assembly is distrusted). Reads the seed list + the quarantine list
(``qc_contaminated_genomes.csv``, written by ``emit``), writes a clean seed list, and PRINTS every
dropped seed (never a silent drop). Matched on the numeric accession core, so a GCA/GCF twin of a
quarantined genome is dropped too.

Per-species fallback = abstention: a dropped species does not seed its own curve. It is not erased
from the calibration -- it still appears as a >=90%-16S NEIGHBOUR when other seeds search -- it
just does not anchor a curve with its own (possibly contaminated) 16S.

Usage: filter_seeds.py <seeds.txt> <seeds.clean.txt> [quarantine.csv]
"""
import os
import sys

# Reach src/quarantine through the repository root rather than by counting parents. This file
# is read from two locations at different depths, so a fixed parent count is right in one and
# silently wrong in the other.
import paths  # noqa: E402
sys.path.insert(0, os.path.join(paths.REPO, "src"))
import quarantine


def main():
    if len(sys.argv) < 3:
        sys.exit("usage: filter_seeds.py <seeds.txt> <seeds.clean.txt> [quarantine.csv]")
    seeds_fp, out_fp = sys.argv[1], sys.argv[2]
    qpath = sys.argv[3] if len(sys.argv) > 3 else quarantine.DEFAULT_QUARANTINE_PATH
    cores = quarantine.load_quarantine(qpath)  # hard-fails if the gate has not run (no silent empty)
    seeds = [ln.strip() for ln in open(seeds_fp) if ln.strip()]
    kept, dropped = quarantine.partition(seeds, cores)
    with open(out_fp, "w") as f:
        for a in kept:
            f.write(a + "\n")
    print(f"seeds: {len(seeds)} in -> {len(kept)} kept, {len(dropped)} quarantined")
    for a in dropped:
        print(f"  DROPPED contaminated seed: {a}")


if __name__ == "__main__":
    main()
