#!/usr/bin/env python3
"""fastANI between genomes of the type strains. Two tables of values, without a verdict:

  * ani_type_genome_pairs.csv     the genomes NCBI holds of one type strain, every pair of them. A low value
                                  means that two assemblies filed for one type strain are not of one strain.
  * ani_between_type_strains.csv  the genomes that represent the type strains, every one against every other,
                                  with the part of each genome that aligns.

Both hold the two directions of a pair and the lower of them. fastANI runs at its default settings (k-mer 16,
fragments of 3,000 nt, minimum shared fraction 0.2), so a pair that shares less than a fifth of the smaller
genome, or lies below its range, has no value. The genomes are those the build admits (sources.genome_admitted)
and has not set aside (qc_contaminated_genomes.csv).

The version of fastANI is checked before it runs, a run that fails stops the build, and the tables do not depend
on the number of processors.

Run as a stage: `bash src/run.sh ani` (it also runs inside `run.sh pipeline`, after `fallback`).
"""
from __future__ import annotations

import collections
import concurrent.futures
import itertools
import os
import sys
import tempfile

import pandas as pd

import checks  # noqa: F401  -- registers the check run below
import lib
import schemas
import snapshot
import sources
import version

FASTANI_VERSION = version.FASTANI_VERSION
WORKERS = min(16, max(1, (os.cpu_count() or 4) - 4))

PAIRS = lib.schema(
    "ani_type_genome_pairs",
    ["lpsn_id", "name", "accession_a", "accession_b", "ani_a_to_b", "ani_b_to_a", "ani_min", "status"],
    key=["lpsn_id", "accession_a", "accession_b"],
)


def fastani(accs: list[str], threads: int = 1) -> dict[tuple[str, str], tuple[float, float]]:
    """(query, reference) -> (ANI, the part of the query that aligns), in %, for each pair fastANI reports."""
    path = {a: lib.staged_genome_path(a) for a in accs}
    absent = lib.stable_sorted(a for a, p in path.items() if p is None)
    lib.require(not absent, f"genomes not staged: {absent[:3]}")
    acc = {p: a for a, p in path.items()}
    hit = {}
    with tempfile.TemporaryDirectory(prefix="ltdb_ani_") as d:
        listed, out = f"{d}/genomes.list", f"{d}/out.ani"
        with open(listed, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(path[a] for a in lib.stable_sorted(path)) + "\n")
        lib.run_cmd(["fastANI", "--ql", listed, "--rl", listed, "-t", str(threads), "-o", out], quiet=True)
        for line in lib.read_text_lf(out).split("\n"):
            if line:
                q, r, ani, aligned, total = line.split("\t")
                hit[acc[q], acc[r]] = (float(ani), 100 * int(aligned) / int(total))
    lib.run_check("fastani_read_every_genome", (set(path), {q for q, r in hit if q == r}))
    return hit


def both_ways(hit, a: str, b: str) -> dict[str, str]:
    """The two directions of a pair as they stand in the tables."""
    ab, ba = hit.get((a, b)), hit.get((b, a))
    return {"ani_a_to_b": f"{ab[0]:.3f}" if ab else "", "ani_b_to_a": f"{ba[0]:.3f}" if ba else "",
            "ani_min": f"{min(ab[0], ba[0]):.3f}" if ab and ba else "",
            "coverage_a": f"{ab[1]:.2f}" if ab else "", "coverage_b": f"{ba[1]:.2f}" if ba else ""}


def within_type_strains(genomes_of: dict[str, list[str]], name: dict[str, str]) -> list[dict]:
    """One row per pair of genomes of one type strain. genomes_of: lpsn_id -> its genomes."""
    several = {i: lib.stable_sorted(accs) for i, accs in genomes_of.items() if len(accs) > 1}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
        hits = dict(zip(several, ex.map(fastani, several.values())))
    rows = []
    for i, accs in several.items():
        for a, b in itertools.combinations(accs, 2):
            v = both_ways(hits[i], a, b)
            n = bool(v["ani_a_to_b"]) + bool(v["ani_b_to_a"])
            rows.append({"lpsn_id": i, "name": name[i], "accession_a": a, "accession_b": b,
                         **{k: v[k] for k in ("ani_a_to_b", "ani_b_to_a", "ani_min")},
                         "status": ("no_alignment", "one_direction_only", "ok")[n]})
    return rows


def between_type_strains(reps: list[dict]) -> list[dict]:
    """One row per pair of representative type genomes that fastANI reports."""
    rep = {r["accession"]: r for r in reps}
    hit = fastani(list(rep), WORKERS)
    return [{"lpsn_id_a": rep[a]["lpsn_id"], "name_a": rep[a]["name"], "accession_a": a,
             "lpsn_id_b": rep[b]["lpsn_id"], "name_b": rep[b]["name"], "accession_b": b, **both_ways(hit, a, b)}
            for a, b in sorted({lib.canon_pair(q, r) for q, r in hit if q != r})]


def main() -> int:
    lib.assert_deterministic_env()
    lib.assert_tool_version("fastANI", ["fastANI", "--version"], r"version (\d+\.\d+)", FASTANI_VERSION,
                            hint="conda activate lactotypedb")
    T = snapshot.TABLES
    set_aside = set(lib.read_table(f"{T}/qc_contaminated_genomes.csv")["accession"])
    genomes_of, name = collections.defaultdict(list), {}
    for r in lib.read_table(f"{T}/type_genomes.csv").itertuples(index=False):
        # A genome NCBI has withdrawn is not staged (stage.py), and represents nothing.
        if sources.genome_admitted(r.passes_mimag) and r.accession not in set_aside and lib.staged_genome_path(r.accession):
            genomes_of[r.lpsn_id].append(r.accession)
            name[r.lpsn_id] = r.name
    rows = within_type_strains(genomes_of, name)
    h = lib.write_table(pd.DataFrame(rows, columns=list(PAIRS.columns)), f"{T}/ani_type_genome_pairs.csv", PAIRS)
    print(f"ani_type_genome_pairs.csv     {len(rows)} pairs of genomes of {len({r['lpsn_id'] for r in rows})} type strains  sha256 {h[:16]}")
    for r in sorted(rows, key=lambda r: float(r["ani_min"] or 0))[:3]:
        print(f"    lowest: {r['ani_min'] or r['status']}  {r['name']}  {r['accession_a']} {r['accession_b']}")
    reps = lib.read_table(f"{T}/representative_genome.csv").to_dict("records")
    rows = between_type_strains(reps)
    h = lib.write_table(pd.DataFrame(rows, columns=list(schemas.ANI_BETWEEN_TYPE_STRAINS.columns)),
                        f"{T}/ani_between_type_strains.csv", schemas.ANI_BETWEEN_TYPE_STRAINS)
    print(f"ani_between_type_strains.csv  {len(rows)} pairs of {len(reps)} type genomes  sha256 {h[:16]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
