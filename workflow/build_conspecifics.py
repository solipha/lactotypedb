#!/usr/bin/env python
"""Extract the conspecific 16S of the stackebrandtcurves campaign: the set step 3 of the amplicon
workflow filters against, and the non-type benchmark the false-novelty test scores.

    python build_conspecifics.py [<filter FASTA>] [--benchmark <table>]

For each seed, which is one of the representative type genomes, a neighbour genome at whole-genome
ANI >= 95 to the seed is a conspecific, excluding the seed's own assembly. Its 16S, taken from the
RefSeq 16S database the campaign built, is written to the filter FASTA under the species of the
first seed, in sorted seed order, that admits it. Step 3 withdraws a variant that matches one of
these sequences as a sequence of a described species, so the filter keeps every assembly the
search returned, type material included.

The benchmark table describes the same sequences. Each carries the species of the seed closest
to its assembly by ANI, every species whose seed admits that assembly, and whether the assembly is
designated as type material in the release or sits in the contamination quarantine. ANI is a
property of the assembly pair, while a seed's 16S search lists only some of an assembly's copies,
so the closest seed is taken over every seed that lists the assembly and applies to all of its
copies. A seed lists an assembly only where its search returned one of the assembly's copies, and
the 107 seeds whose search never started list none, so the campaign holds the ANI of an assembly to
some of the type genomes of its genus only. benchmark_ani_pairs.tsv completes it: every further
pair at ANI >= 95 between a benchmark assembly and a seed of the same genus, computed with the
fastANI version and arguments the campaign used. The closest seed and the species within 95 are
taken over both. The false-novelty test scores the rows marked benchmark=yes, the sequences from assemblies
of neither kind, against the closest seed's species. A sequence within 95% ANI of the seeds of two
species belongs to the closer one, and a type-material assembly is source material of the
reference rather than a held-out strain.

Conspecificity is decided by ANI, which is genome truth under Kim 2014. Selecting neighbours by 16S
identity instead would choose the queries on the same quantity the test measures, and the test
would report the selection rule.

The filter FASTA's headers are ">seqid Genus species", read by stage3_novelty.sh. The benchmark
table is read by unified_score.py and sensitivity_ani_bound.py.
"""
import argparse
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
from species_rank import species_rank  # noqa: E402

SC_OUT = os.path.join(paths.REFSEQ_CACHE, "sc_out")
REFSEQ_16S = os.path.join(paths.REFSEQ_CACHE, "refseq_data", "refseq_16S.fasta")
SEEDS_MAP = os.path.join(paths.DB_OUTPUT_ROOT, "tables", "representative_genome.csv")
TYPE_GENOMES = os.path.join(paths.DB_OUTPUT_ROOT, "tables", "type_genomes.csv")
SEEDS = os.path.join(paths.REPO, "data", "classifier", "seeds.txt")
ANI_SAME_SPECIES = 95.0  # Kim 2014 / Goris 2007 / Jain 2018
BENCHMARK_FIELDS = ["seqid", "assembly", "filter_species", "closest_seed", "closest_species",
                    "closest_ani", "species_within_95", "type_material", "quarantined", "benchmark"]
BENCHMARK_PAIRS = os.path.join(paths.CLASSIFIER_OUT, "validation", "benchmark_ani_pairs.tsv")
PAIR_FIELDS = ["seed_assembly", "subject_assembly", "ani", "fragments_aligned", "fragments_total"]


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


def type_material_cores():
    """Numeric accession cores of every assembly the release designates as type material."""
    with open(TYPE_GENOMES) as f:
        return {quarantine.accession_core(r["accession"]) for r in csv.DictReader(f)}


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


def admissions(seqs, sp, accs):
    """Every (seed, seqid, subject assembly, ANI) at ANI >= 95, in sorted seed order and file order,
    with the seed's own assembly and sequences under 1,200 nt left out; the ANI of every (seed,
    subject assembly) pair listed at ANI >= 95, whichever copies the search returned; and the
    counts of seeds with and without campaign output."""
    rows, pairs, n_seeds, n_missing = [], {}, 0, 0
    for seed_acc in accs:
        f = os.path.join(SC_OUT, f"{seed_acc}_pctid_ani.txt")
        if not os.path.exists(f):
            # A clean seed the campaign never produced output for. Count it and name it: a
            # silently absent seed is a hole in the design, not an empty result.
            n_missing += 1
            continue
        if not sp.get(seed_acc):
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
                    ani = float(v[ai])
                    # One ANI per assembly pair. A second value for the same pair means the
                    # output file is not the campaign's, and the closest seed would depend on
                    # which row was read last.
                    if pairs.setdefault((seed_acc, v[sa]), ani) != ani:
                        sys.exit(f"FATAL: {f} lists {v[sa]} at two ANI values")
                    seqid = v[si]
                    if seqid in seqs and len(seqs[seqid]) >= 1200:
                        rows.append((seed_acc, seqid, v[sa], ani))
    return rows, pairs, n_seeds, n_missing


def with_benchmark_pairs(pairs, seeds):
    """The campaign's (seed, subject assembly) -> ANI pairs joined with benchmark_ani_pairs.tsv.

    Each added pair must name a seed of the roster, carry ANI >= 95 and be absent from the
    campaign's pairs, so the table completes the campaign's pairs and cannot replace one."""
    roster, out, n = set(seeds), dict(pairs), 0
    with open(BENCHMARK_PAIRS, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        if next(rd) != PAIR_FIELDS:
            sys.exit(f"FATAL: {BENCHMARK_PAIRS} does not carry the header {PAIR_FIELDS}")
        for row in rd:
            seed, subject, ani = row[0], row[1], float(row[2])
            if seed not in roster:
                sys.exit(f"FATAL: {BENCHMARK_PAIRS} names {seed}, which is not a seed of the clean roster")
            if ani < ANI_SAME_SPECIES:
                sys.exit(f"FATAL: {BENCHMARK_PAIRS} holds {seed} {subject} at ANI {ani}, below {ANI_SAME_SPECIES}")
            if (seed, subject) in out:
                sys.exit(f"FATAL: {BENCHMARK_PAIRS} repeats the pair {seed} {subject}")
            out[(seed, subject)] = ani
            n += 1
    print(f"  benchmark ANI pairs: {n} added to the campaign's {len(pairs)} pairs at ANI >= {ANI_SAME_SPECIES:g}")
    return out


def closest_by_assembly(pairs, sp):
    """subject assembly -> (closest seed, its ANI), and subject assembly -> the species of every
    seed that lists it at ANI >= 95. Ties on ANI go to the lower seed accession, so the choice
    does not depend on file order."""
    closest, within = {}, {}
    for (seed_acc, subject), ani in pairs.items():
        c = closest.get(subject)
        if c is None or (-ani, seed_acc) < (-c[1], c[0]):
            closest[subject] = (seed_acc, ani)
        within.setdefault(subject, set()).add(species_rank(sp[seed_acc]))
    return closest, within


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", nargs="?", default="conspecifics.fasta", help="the filter FASTA")
    ap.add_argument("--benchmark", default=None, help="also write the benchmark table here")
    a = ap.parse_args()
    seqs = load_16s()
    sp = seed_species()
    accs = clean_seeds()
    rows, pairs, n_seeds, n_missing = admissions(seqs, sp, accs)

    first, assembly = {}, {}
    for seed_acc, seqid, subject, ani in rows:
        if seqid not in first:
            first[seqid] = seed_acc
            assembly[seqid] = subject
    closest, within = closest_by_assembly(with_benchmark_pairs(pairs, accs), sp)

    order = list(dict.fromkeys(r[1] for r in rows))     # first admission, as the filter is written
    with open(a.out, "w") as o:
        for seqid in order:
            o.write(f">{seqid} {sp[first[seqid]]}\n{seqs[seqid]}\n")
    # Report the design's coverage alongside its yield. A conspecific set built from a partial
    # campaign is a partial design, and stating the coverage keeps the count from being read as
    # complete.
    print(f"wrote {len(order)} conspecific 16S from {n_seeds} seeds -> {a.out}")
    print(f"  clean seed roster: {len(accs)}  |  with campaign output: {n_seeds}  |  "
          f"MISSING output: {n_missing}")
    if n_missing:
        print(f"  WARNING: {n_missing}/{len(accs)} clean seeds have no *_pctid_ani.txt. The conspecific "
              f"set covers {100 * n_seeds / len(accs):.1f}% of the design, not 100%.")

    if a.benchmark:
        tm, qc = type_material_cores(), quarantine.load_quarantine()
        n_bench = 0
        with open(a.benchmark, "w", newline="\n") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(BENCHMARK_FIELDS)
            for seqid in sorted(order):
                core = quarantine.accession_core(assembly[seqid])
                is_tm, is_q = core in tm, core in qc
                bench = not is_tm and not is_q
                n_bench += bench
                seed_acc, ani = closest[assembly[seqid]]
                w.writerow([seqid, assembly[seqid], sp[first[seqid]], seed_acc, sp[seed_acc], f"{ani:g}",
                            ";".join(sorted(within[assembly[seqid]])), "yes" if is_tm else "no",
                            "yes" if is_q else "no", "yes" if bench else "no"])
        print(f"wrote the benchmark table -> {a.benchmark}: {n_bench} of {len(order)} sequences are "
              f"non-type, from neither a type-material nor a quarantined assembly")


if __name__ == "__main__":
    main()
