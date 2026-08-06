#!/usr/bin/env python
"""Extract non-type conspecific 16S from the stackebrandtcurves campaign for the family-wide
false-novelty test.

For each seed, which is one of the representative type genomes, a neighbour genome at whole-genome
ANI >= 95 to the seed is a conspecific, excluding the seed's own assembly. Its 16S, taken from the
RefSeq 16S database the campaign built, becomes a query whose correct answer is the seed's species.
A query returning 'not assigned' is a false-novelty call.

Conspecificity is decided by ANI, which is genome truth under Kim 2014. Selecting neighbours by 16S
identity instead would choose the queries on the same quantity the test measures, and the test
would report the selection rule.

Output: a FASTA whose headers are ">seqid Expected genus species", ready for
conspecific_falsenovelty.py.
"""
import csv
import os
import sys

import paths

# Reach src/quarantine through the repository root rather than by counting parents. This file
# is read from two locations at different depths, so a fixed parent count is right in one and
# silently wrong in the other.
import paths  # noqa: E402
sys.path.insert(0, os.path.join(paths.REPO, "src"))
import quarantine  # noqa: E402

SC_OUT = os.path.join(paths.REFSEQ_CACHE, "sc_out")
REFSEQ_16S = os.path.join(paths.REFSEQ_CACHE, "refseq_data", "refseq_16S.fasta")
SEEDS_MAP = os.path.join(paths.DB_OUTPUT_ROOT, "tables", "representative_genome.csv")
SEEDS = os.path.join(paths.REPO, "data", "classifier", "seeds.txt")
ANI_SAME_SPECIES = 95.0  # Kim 2014 / Goris 2007 / Jain 2018


def load_16s():
    seqs, name, buf = {}, None, []
    for line in open(REFSEQ_16S):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def seed_species():
    m = {}
    with open(SEEDS_MAP) as f:
        for r in csv.DictReader(f):
            m[r["accession"]] = r["name"]
    return m


def clean_seeds():
    """The quarantine-filtered seed roster, in stable order.

    Derived here from the seed list and the quarantine, rather than read from the campaign's
    transient seeds.clean.txt or recovered by globbing its output directory. Globbing the outputs
    is what the campaign driver explicitly warns against: a seed that ran before it was
    quarantined still has its cached *_pctid_ani.txt on disk, and a glob silently re-admits it.
    One such orphan exists (GCF_005404815.1, a contaminated assembly); it was excluded only
    incidentally, because that accession happens to be absent from representative_genome.csv.

    quarantine.partition is the same function filter_seeds.py drives the campaign with, imported
    rather than re-implemented, so the roster here cannot drift from the roster that ran.
    load_quarantine hard-fails if the gate has not run, so an empty quarantine can never be read
    as "nothing is contaminated".
    """
    cores = quarantine.load_quarantine()
    seeds = [ln.strip() for ln in open(SEEDS) if ln.strip()]
    kept, dropped = quarantine.partition(seeds, cores)
    for a in dropped:
        print(f"  excluded quarantined seed: {a}")
    return sorted(kept)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "conspecifics.fasta"
    seqs = load_16s()
    sp = seed_species()
    accs = clean_seeds()
    seen, n, n_seeds, n_missing = set(), 0, 0, 0
    with open(out, "w") as o:
        for seed_acc in accs:
            f = os.path.join(SC_OUT, f"{seed_acc}_pctid_ani.txt")
            if not os.path.exists(f):
                # A clean seed the campaign never produced output for. Count it and name it: a
                # silently absent seed is a hole in the design, not an empty result.
                n_missing += 1
                continue
            species = sp.get(seed_acc)
            if not species:
                continue
            n_seeds += 1
            with open(f) as fh:
                header = fh.readline().rstrip("\n").split("\t")
                try:
                    ai, si, sa = (header.index("ani"), header.index("subject_seqid"),
                                  header.index("subject_assembly"))
                except ValueError:
                    continue
                for line in fh:
                    v = line.rstrip("\n").split("\t")
                    if len(v) <= max(ai, si, sa) or v[ai] in ("", "NA"):
                        continue
                    if float(v[ai]) >= ANI_SAME_SPECIES and v[sa] != seed_acc:
                        seqid = v[si]
                        if seqid in seqs and seqid not in seen and len(seqs[seqid]) >= 1200:
                            seen.add(seqid)
                            o.write(f">{seqid} {species}\n{seqs[seqid]}\n")
                            n += 1
    # Report the design's coverage alongside its yield. A conspecific set built from a partial
    # campaign is a partial design, and stating the coverage keeps the count from being read as
    # complete.
    print(f"wrote {n} non-type conspecific 16S from {n_seeds} seeds -> {out}")
    print(f"  clean seed roster: {len(accs)}  |  with campaign output: {n_seeds}  |  "
          f"MISSING output: {n_missing}")
    if n_missing:
        print(f"  WARNING: {n_missing}/{len(accs)} clean seeds have no *_pctid_ani.txt. The conspecific "
              f"set covers {100 * n_seeds / len(accs):.1f}% of the design, not 100%.")


if __name__ == "__main__":
    main()
