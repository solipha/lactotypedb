#!/usr/bin/env python3
"""Sensitivity of the non-type conspecific results to the ANI bound that admits a conspecific.

    python workflow/sensitivity_ani_bound.py --outdir <dir> [--bound 96]
                                             [--filter-d <stage3/filter_d.matched.tsv>]

Rebuilds the ANI of every conspecific 16S rRNA gene sequence's assembly to the seed genomes that
admit it, with build_conspecifics.py's own roster, reader and closest-seed rule, and stops unless
the rebuilt set equals outputs/classifier/validation/family_conspecifics.fasta and the closest seed
of every sequence equals the one validation/conspecific_benchmark.tsv records. The Unassigner
hard-default cells at full length, V3-V4 and V4 are then rescored on the benchmark sequences whose
ANI to their closest type genome is at or above --bound, with unified_score.py's own reader and
scorer, under its rule (rule within95: a call naming any species within 95% ANI of the assembly is
resolved) and with the closest type genome's species alone (rule closest). Given a stage 3 run's
filter d match table, the withdrawals are recounted against the filter set restricted to the
sequences at or above the same bound to their closest type genome.

Writes conspecific_ani.tsv (one row per sequence) and conspecific_cells_by_bound.tsv. Reads the
stackebrandtcurves campaign output and the Living Tree Project cells from the locations paths.py
names, which this repository does not redistribute.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_conspecifics as bc  # noqa: E402
import paths  # noqa: E402

# Every input outside the repository's tracked files, checked before unified_score is imported,
# because that import reads canonical_label_map.tsv. Each entry: path, the variable that relocates it,
# and what it is.
REQUIRED = [
    (bc.REFSEQ_16S, "REFSEQ_CACHE", "the campaign's RefSeq 16S database"),
    (bc.SC_OUT, "REFSEQ_CACHE", "the campaign's ANI output"),
    (bc.SEEDS, None, "the seed roster"),
    (os.path.join(paths.CLASSIFIER_OUT, "canonical_label_map.tsv"), None,
     "the label map workflow/build_canonical_species.py writes"),
    (paths.MATRIX_OUT, "LTDB_MATRIX_OUT", "the per-query outputs of the LactoTypeDB scoring campaign"),
    (paths.LTP_RAW, "LTDB_LTP_RAW", "the per-query outputs of the Living Tree Project scoring campaign"),
]
if __name__ == "__main__":
    paths.require_inputs(REQUIRED)
import unified_score as us  # noqa: E402

REGIONS = ("full_length", "V3-V4", "V4")


def rebuild_ani():
    """Two maps over the conspecific sequences, by build_conspecifics.py's own admissions:
    seqid -> (ani, seed, subject assembly, species) of the first seed that admits it, and
    seqid -> (ani, seed) of the seed closest to its assembly."""
    seqs = bc.load_16s()
    sp = bc.seed_species()
    seeds = bc.clean_seeds()
    rows, pairs, _, _ = bc.admissions(seqs, sp, seeds)
    by_assembly, _ = bc.closest_by_assembly(bc.with_benchmark_pairs(pairs, seeds), sp)
    first, closest = {}, {}
    for seed_acc, seqid, subject, ani in rows:
        if seqid not in first:
            first[seqid] = (ani, seed_acc, subject, sp[seed_acc])
            seed, best = by_assembly[subject]
            closest[seqid] = (best, seed)
    return first, closest


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--bound", type=float, default=96.0)
    ap.add_argument("--filter-d", default=None)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    first, closest = rebuild_ani()
    val = os.path.join(paths.REPO, "outputs", "classifier", "validation")
    dep = set()
    with open(os.path.join(val, "family_conspecifics.fasta")) as fh:
        for line in fh:
            if line.startswith(">"):
                dep.add(line[1:].split()[0])
    if set(first) != dep:
        sys.exit(f"FATAL: rebuilt {len(first)} sequences, deposited {len(dep)}; only rebuilt "
                 f"{len(set(first) - dep)}, only deposited {len(dep - set(first))}. The campaign "
                 f"output on this machine is not the one the deposited set was built from.")
    with open(os.path.join(val, "conspecific_benchmark.tsv"), newline="") as fh:
        table = {r["seqid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    if set(table) != dep:
        sys.exit("FATAL: conspecific_benchmark.tsv does not hold the sequences of family_conspecifics.fasta")
    moved = [q for q in dep if table[q]["closest_seed"] != closest[q][1]]
    if moved:
        sys.exit(f"FATAL: {len(moved)} sequences have a closest seed other than the benchmark table's, "
                 f"for example {moved[0]}")
    bench = {q for q in dep if table[q]["benchmark"] == "yes"}
    keep = {q for q in bench if closest[q][0] >= a.bound}
    print(f"conspecific sequences {len(dep)}; benchmark {len(bench)}; benchmark at ANI >= {a.bound:g} to "
          f"the closest type genome: {len(keep)}; between {bc.ANI_SAME_SPECIES:g} and {a.bound:g}: "
          f"{len(bench) - len(keep)}")
    with open(os.path.join(a.outdir, "conspecific_ani.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["seqid", "seed", "subject_assembly", "ani", "species", "closest_seed", "closest_ani",
                    "benchmark"])
        for q in sorted(first):
            w.writerow([q, first[q][1], first[q][2], first[q][0], first[q][3], closest[q][1], closest[q][0],
                        table[q]["benchmark"]])

    rows = []
    cells = list(us.read_unassigner_ltp("ltp_raw")) + list(us.read_unassigner_460("b2"))
    for method, ref, cfg, region, axis, d, src in cells:
        if axis != "falsenovelty" or region not in REGIONS or "hard" not in cfg:
            continue
        # unified_score.expected_for has already restricted d to the benchmark's queries.
        for label, sub in ((f"ani{bc.ANI_SAME_SPECIES:g}", d),
                           (f"ani{a.bound:g}", {q: v for q, v in d.items() if q in keep})):
            for rule, closest_only in (("within95", False), ("closest", True)):
                c, n, ein = us.score_cell(sub, axis, closest_only=closest_only)
                rows.append((ref, cfg, region, label, rule, n, c["correct1"], c["wrong1"],
                             c["ambiguous"], c["none"]))
    rows.sort()
    with open(os.path.join(a.outdir, "conspecific_cells_by_bound.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["reference", "config", "region", "bound", "rule", "n", "resolved", "misassigned",
                    "ambiguous", "no_call"])
        w.writerows(rows)
    for r in rows:
        print("  " + " | ".join(str(x) for x in r))

    if a.filter_d:
        best_all, best_kept = set(), set()
        with open(a.filter_d) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                q, t = p[0].split(";")[0], p[1].split()[0]
                if t not in closest:
                    sys.exit(f"FATAL: filter d target {t} is not in the conspecific pool")
                best_all.add(q)
                if closest[t][0] >= a.bound:
                    best_kept.add(q)
        print(f"filter d withdrawals: {len(best_all)} against the deposited pool, "
              f"{len(best_kept)} against the pool at ANI >= {a.bound:g} to the closest type genome")


if __name__ == "__main__":
    main()
