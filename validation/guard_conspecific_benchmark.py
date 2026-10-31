#!/usr/bin/env python3
"""Guard for the non-type conspecific benchmark. Standalone, build-only.

    python3 validation/guard_conspecific_benchmark.py

The false-novelty test scores held-out sequences of described species, so a benchmark query must
come from neither an assembly the release designates as type material nor one in the
contamination quarantine. The guard recomputes both from the release tables, rather than reading
the table's own flags, and requires the benchmark rows to be exactly the sequences that pass. It
also requires the table to describe the same sequences as family_conspecifics.fasta, the set step
3 filters against, under the same labels. Each closest species must be the species of the row's
closest seed and one of the species whose seeds admit the assembly, and all copies of one assembly
must carry the same closest seed. Where the stackebrandtcurves output and the seed list are on this
machine, each assembly's closest seed is recomputed from that output as the seed listing the
assembly at the highest ANI. The failures demonstrated are scoring every sequence of the filter
set, which admits the type material the search returns, a type-material row marked
benchmark=yes, the filter's first-seed labels in place of the closest species, and, with the
campaign output, closest seeds taken per 16S copy from the seeds whose search returned that copy.
"""

from __future__ import annotations

import csv
import os
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "workflow"))
import build_conspecifics as bc  # noqa: E402
import quarantine  # noqa: E402
import version  # noqa: E402
from species_rank import species_rank  # noqa: E402

VAL = os.path.join(ROOT, "outputs", "classifier", "validation")
TABLES = os.path.join(ROOT, version.OUTPUT_ROOT, "tables")


def violations(rows: list[dict], tm: set, qc: set) -> list[str]:
    """Benchmark rows whose assembly is type material or quarantined, and other rows that are neither."""
    bad = []
    for r in rows:
        core = quarantine.accession_core(r["assembly"])
        excluded = core in tm or core in qc
        if (r["benchmark"] == "yes") == excluded:
            bad.append(r["seqid"])
    return bad


def label_errors(rows: list[dict], sp: dict) -> list[str]:
    """Rows whose closest species is not their closest seed's, lies outside the species whose seeds
    admit the assembly, or sits below the conspecific ANI bound."""
    return [r["seqid"] for r in rows
            if r["closest_species"] != sp.get(r["closest_seed"])
            or species_rank(r["closest_species"]) not in r["species_within_95"].split(";")
            or float(r["closest_ani"]) < bc.ANI_SAME_SPECIES]


def split_assemblies(rows: list[dict]) -> list[str]:
    """Assemblies whose copies carry more than one closest seed, closest ANI or set of admitting species."""
    seen, bad = {}, set()
    for r in rows:
        key = (r["closest_seed"], r["closest_ani"], r["species_within_95"])
        if seen.setdefault(r["assembly"], key) != key:
            bad.add(r["assembly"])
    return sorted(bad)


def recomputed_closest(pairs: dict) -> dict:
    """assembly -> (seed, ANI) at the highest ANI over every seed listing it, ties to the lower seed
    accession. Re-derived from the campaign's (seed, assembly) ANI, independently of
    build_conspecifics.closest_by_assembly."""
    best = {}
    for (seed, asm), ani in sorted(pairs.items()):
        if asm not in best or ani > best[asm][1]:
            best[asm] = (seed, ani)
    return best


def stale_rows(rows: list[dict], best: dict) -> list[str]:
    """Rows whose closest seed or closest ANI differs from the recomputed one."""
    return [r["seqid"] for r in rows
            if r["assembly"] not in best
            or (r["closest_seed"], r["closest_ani"]) != (best[r["assembly"]][0], f"{best[r['assembly']][1]:g}")]


def main() -> int:
    with open(os.path.join(TABLES, "type_genomes.csv"), newline="") as f:
        tm = {quarantine.accession_core(r["accession"]) for r in csv.DictReader(f)}
    qc = quarantine.load_quarantine()
    sp = bc.seed_species()
    with open(os.path.join(VAL, "conspecific_benchmark.tsv"), newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    fasta = {}
    with open(os.path.join(VAL, "family_conspecifics.fasta")) as f:
        for line in f:
            if line.startswith(">"):
                seqid, label = line[1:].rstrip("\n").split(" ", 1)
                fasta[seqid] = label

    # PASS: one row per filter sequence, under the filter's own label.
    if {r["seqid"] for r in rows} != set(fasta) or len(rows) != len(fasta):
        raise AssertionError("conspecific_benchmark.tsv does not hold the sequences of family_conspecifics.fasta")
    relabelled = [r["seqid"] for r in rows if r["filter_species"] != fasta[r["seqid"]]]
    if relabelled:
        raise AssertionError(f"{len(relabelled)} rows carry a filter label other than the FASTA's: {relabelled[0]}")
    print(f"  PASS  the table describes the {len(fasta)} sequences of family_conspecifics.fasta under their labels")

    # PASS: benchmark rows are exactly the sequences from neither type material nor the quarantine.
    bad = violations(rows, tm, qc)
    if bad:
        raise AssertionError(f"{len(bad)} rows disagree with the release tables on benchmark membership: {bad[0]}")
    n_bench = sum(r["benchmark"] == "yes" for r in rows)
    print(f"  PASS  {n_bench} benchmark rows, none from a type-material or quarantined assembly "
          f"({len(rows) - n_bench} rows left out for that reason)")

    # PASS: the closest species is the closest seed's, and one the assembly's admitting seeds carry.
    off = label_errors(rows, sp)
    if off:
        raise AssertionError(f"{len(off)} rows name a closest species other than their closest seed's: {off[0]}")
    split = split_assemblies(rows)
    if split:
        raise AssertionError(f"{len(split)} assemblies carry two closest seeds across their copies: {split[0]}")
    n_asm = len({r["assembly"] for r in rows})
    print(f"  PASS  every closest species is the closest seed's, at ANI >= {bc.ANI_SAME_SPECIES:g}, and the "
          f"copies of each of the {n_asm} assemblies carry one closest seed")

    # PASS, where the campaign output is on this machine: each assembly's closest seed recomputed.
    adm = None
    missing = [p for p in (bc.SC_OUT, bc.SEEDS, bc.REFSEQ_16S) if not os.path.exists(p)]
    if missing:
        print(f"  SKIP  closest seeds not recomputed, because these inputs are absent: {', '.join(missing)}")
    else:
        seeds = bc.clean_seeds()
        adm, pairs, n_seeds, _ = bc.admissions(bc.load_16s(), sp, seeds)
        best = recomputed_closest(bc.with_benchmark_pairs(pairs, seeds))
        stale = stale_rows(rows, best)
        if stale:
            raise AssertionError(f"{len(stale)} rows have a closest seed other than the campaign output's: {stale[0]}")
        print(f"  PASS  each assembly's closest seed recomputed from the output of {n_seeds} seeds")

    # FAIL: scoring every filter sequence admits the type material the search returns.
    every = [dict(r, benchmark="yes") for r in rows]
    if violations(every, tm, qc):
        print(f"  FAIL  scoring every filter sequence admits {len(violations(every, tm, qc))} sequences "
              f"from type-material or quarantined assemblies")
    else:
        raise AssertionError("the type-material check did not fire on the whole filter set")

    # FAIL: one type-material row planted as benchmark=yes is caught.
    planted = next((r for r in rows if r["benchmark"] == "no"), None)
    if planted is None:
        raise AssertionError("no excluded row to plant; the demonstration cannot run")
    trial = [dict(r, benchmark="yes") if r is planted else r for r in rows]
    if violations(trial, tm, qc) == [planted["seqid"]]:
        print(f"  FAIL  a type-material row marked benchmark=yes is caught ({planted['seqid']})")
    else:
        raise AssertionError("a planted type-material benchmark row was not caught")

    # FAIL: the filter's first-seed labels in place of the closest species.
    n_first = len(label_errors([dict(r, closest_species=r["filter_species"]) for r in rows], sp))
    if n_first:
        print(f"  FAIL  the first-seed labels in place of the closest species give {n_first} rows "
              f"whose species is not their closest seed's")
    else:
        raise AssertionError("the label check did not fire on the first-seed labels")

    # FAIL, with the campaign output: closest seeds taken per 16S copy.
    if adm is not None:
        per_copy = {}
        for seed, seqid, _, ani in adm:
            if seqid not in per_copy or (-ani, seed) < (-per_copy[seqid][1], per_copy[seqid][0]):
                per_copy[seqid] = (seed, ani)
        copy_rows = [dict(r, closest_seed=per_copy[r["seqid"]][0], closest_ani=f"{per_copy[r['seqid']][1]:g}",
                          closest_species=sp[per_copy[r["seqid"]][0]]) for r in rows]
        n_split, n_stale = len(split_assemblies(copy_rows)), len(stale_rows(copy_rows, best))
        if n_split and n_stale:
            print(f"  FAIL  closest seeds taken per 16S copy split {n_split} assemblies and give {n_stale} "
                  f"rows a closest seed other than the campaign output's")
        else:
            raise AssertionError("the per-copy closest seeds were not caught")
    print("guard_conspecific_benchmark: OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
