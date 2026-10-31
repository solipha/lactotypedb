#!/usr/bin/env python3
"""Type-genome coherence: whole-genome ANI over the assemblies deposited for one type strain.

For every type strain with two or more admitted, non-quarantined type genomes, compute fastANI over
each within-species genome pair and report whether the assemblies agree, a QC that the multiple
assemblies filed for one type strain are the same organism. The comparison is intra-species. Only
genomes sharing an `lpsn_id` are ever compared. Two artefacts, both derived on every build from
the frozen type-genome roster (`type_genomes.csv`) and the staged genomes, so neither is an orphan:

  * ani_type_genome_pairs.csv       one row per unordered within-species pair: both fastANI
                                    directions and their minimum, which is the conservative pair ANI.
  * ani_coherence_type_genomes.csv  one row per type strain: pair coverage, min/mean/max ANI, and a
                                    >=97 / >=95 coherence verdict. 97% is the same-species
                                    agreement bar (a set below it is a candidate mislabel and is
                                    confirmed by dDDH before any action); 95% is the ANI species
                                    boundary (Kim 2014).

Guards, each able to go loud on real data:
  * pin fastANI to one version at the point of use -- a live tool version reaching a deposited
    table would let two environments produce two artefacts from one frozen input.
  * canonicalise each pair to sorted(accessions) and take the ANI as the minimum over both
    fastANI directions, so (a,b) and (b,a) are one observation with one conservative value.
  * honor the genome quarantine: a distrusted (contaminated) assembly is dropped before pairing,
    the same as every other genome-level consumer.
  * apply the CheckM admission rule (sources.genome_admitted), as stage.py does when it stages
    genomes, so every genome paired is one the build stages, and a rebuild that downloads its
    genomes computes the same pairs as one that reads the genome archive.
  * enumerate the complete pair design; a pair whose genome is not on disk is written with its
    reason, never silently absent, and the per-type-strain coverage is stated in `note`.
  * ANI in the same-species range sits well inside fastANI's reliable band, so the >=95/>=97
    verdicts are real measurements; a pair fastANI cannot align at all is recorded, not read low.
  * a fastANI run that fails stops the build before either table is written, so a dead subprocess
    is never recorded as a pair status.
  * deterministic: the per-type-strain fastANI runs concurrently for speed, but each call is
    single-threaded and independent, results are aggregated in sorted type-strain order with a fixed
    pair-direction rule, and ANI is rounded to 3 dp on write, so the artefact is byte-identical
    however many workers run (verified against the serial output).
"""
from __future__ import annotations

import collections
import concurrent.futures
import os
import shutil
import sys
import tempfile

import pandas as pd

import lib
import quarantine
import sources
import snapshot
import version

FASTANI = "fastANI"
FASTANI_VERSION = version.FASTANI_VERSION
GENOME_DIR = "data/genomes"
WORKERS = min(16, max(1, (os.cpu_count() or 4) - 4))  # execution-only; does not reach the artefact
TYPE_GENOMES = f"{snapshot.TABLES}/type_genomes.csv"
PAIRS_OUT = f"{snapshot.TABLES}/ani_type_genome_pairs.csv"
COHERENCE_OUT = f"{snapshot.TABLES}/ani_coherence_type_genomes.csv"

PAIRS_SCHEMA = lib.schema(
    "ani_type_genome_pairs",
    ["lpsn_id", "name", "accession_a", "accession_b",
     "ani_a_to_b", "ani_b_to_a", "ani_min", "status"],
    key=["lpsn_id", "accession_a", "accession_b"],
)
COHERENCE_SCHEMA = lib.schema(
    "ani_coherence_type_genomes",
    ["lpsn_id", "name", "n_type_genomes", "n_pairs_expected", "n_pairs_with_ani",
     "min_ani", "mean_ani", "max_ani", "coherent_ge97", "coherent_ge95", "note"],
    key=["lpsn_id"],
)


def genome_path(acc: str) -> str | None:
    """The staged genome for `acc`, gzipped or not (fastANI reads .fna.gz directly). None if absent."""
    return lib.staged_genome_path(acc, GENOME_DIR)


def fastani_all_vs_all(paths: list[str]) -> dict[tuple[str, str], float]:
    """fastANI over `paths` as both query and reference list, single-threaded, in its own tempdir
    (so concurrent species never collide). Returns {(query_path, ref_path): ani}, and raises
    lib.LactoError naming the genomes where fastANI exits non-zero."""
    if len(paths) < 2:
        return {}
    d = tempfile.mkdtemp(prefix="ani_coherence_")
    try:
        ql = os.path.join(d, "genomes.list")
        out = os.path.join(d, "out.ani")
        with open(ql, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(paths) + "\n")
        try:
            lib.run_cmd([FASTANI, "--ql", ql, "--rl", ql, "-o", out], quiet=True)
        except lib.LactoError as exc:
            raise lib.LactoError(f"fastANI failed on {paths}: {exc}") from exc
        ani: dict[tuple[str, str], float] = {}
        if os.path.exists(out):
            for line in open(out, encoding="utf-8").read().splitlines():
                f = line.split("\t")
                if len(f) >= 3:
                    ani[(f[0], f[1])] = float(f[2])
        return ani
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main() -> int:
    lib.assert_tool_version(
        FASTANI, [FASTANI, "--version"], r"version (\d+\.\d+)", FASTANI_VERSION,
        hint="conda activate lactotypedb",
    )
    tg = lib.read_table(TYPE_GENOMES)
    cores = quarantine.load_quarantine()

    # Group admitted, non-quarantined type genomes by type strain, in stable input order.
    species: "collections.OrderedDict[str, dict]" = collections.OrderedDict()
    for lpsn_id, name, acc, passes in zip(tg["lpsn_id"], tg["name"], tg["accession"], tg["passes_mimag"]):
        if not sources.genome_admitted(passes) or quarantine.is_quarantined(acc, cores):
            continue
        e = species.setdefault(lpsn_id, {"name": name, "accs": []})
        e["accs"].append(acc)

    # Per type strain: sorted accessions, their staged genome paths.
    work: dict[str, dict] = {}
    for lpsn_id in species:
        accs = lib.stable_sorted(set(species[lpsn_id]["accs"]))
        if len(accs) < 2:
            continue
        paths = {a: genome_path(a) for a in accs}
        work[lpsn_id] = {
            "name": species[lpsn_id]["name"],
            "accs": accs,
            "paths": paths,
            "staged": [paths[a] for a in accs if paths[a]],
        }

    # fastANI per type strain, concurrently (each call single-threaded and independent).
    ani_by_species: dict[str, dict] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(fastani_all_vs_all, w["staged"]): lid for lid, w in work.items()}
        for fut in concurrent.futures.as_completed(futs):
            ani_by_species[futs[fut]] = fut.result()

    # Build both tables in sorted type-strain order -> deterministic regardless of worker count.
    pair_rows: list[list[str]] = []
    coh_rows: list[list[str]] = []
    for lpsn_id in lib.stable_sorted(work):
        w = work[lpsn_id]
        name, accs, paths = w["name"], w["accs"], w["paths"]
        ani = ani_by_species[lpsn_id]
        pair_min: list[float] = []
        for i in range(len(accs)):
            for j in range(i + 1, len(accs)):
                a, b = accs[i], accs[j]  # a < b by stable_sorted
                if not paths[a] or not paths[b]:
                    missing = ",".join(x for x in (a, b) if not paths[x])
                    pair_rows.append([lpsn_id, name, a, b, "", "", "", f"genome_not_staged:{missing}"])
                    continue
                ab = ani.get((paths[a], paths[b]))
                ba = ani.get((paths[b], paths[a]))
                vals = [v for v in (ab, ba) if v is not None]
                if not vals:
                    pair_rows.append([lpsn_id, name, a, b, "", "", "", "no_alignment"])
                    continue
                m = min(vals)
                pair_min.append(m)
                pair_rows.append([
                    lpsn_id, name, a, b,
                    f"{ab:.3f}" if ab is not None else "",
                    f"{ba:.3f}" if ba is not None else "",
                    f"{m:.3f}",
                    "ok" if (ab is not None and ba is not None) else "one_direction_only",
                ])

        n = len(accs)
        n_exp = n * (n - 1) // 2
        n_ani = len(pair_min)
        notes: list[str] = []
        if len(w["staged"]) < n:
            notes.append(f"{len(w['staged'])}/{n} type genomes staged")
        if n_ani < n_exp:
            notes.append(f"{n_ani}/{n_exp} pairs computed")
        if n_ani:
            coh_rows.append([
                lpsn_id, name, str(n), str(n_exp), str(n_ani),
                f"{min(pair_min):.3f}", f"{sum(pair_min) / n_ani:.3f}", f"{max(pair_min):.3f}",
                str(all(v >= 97.0 for v in pair_min)), str(all(v >= 95.0 for v in pair_min)),
                "; ".join(notes),
            ])
        else:
            coh_rows.append([
                lpsn_id, name, str(n), str(n_exp), "0",
                "", "", "", "", "", "; ".join(notes) or "no pairs computable",
            ])

    lib.write_table(pd.DataFrame(pair_rows, columns=list(PAIRS_SCHEMA.columns)), PAIRS_OUT, PAIRS_SCHEMA)
    lib.write_table(pd.DataFrame(coh_rows, columns=list(COHERENCE_SCHEMA.columns)), COHERENCE_OUT, COHERENCE_SCHEMA)

    incoherent = [r[1] for r in coh_rows if r[8] == "False"]
    incomplete = [r for r in coh_rows if r[10]]
    print(f"ani_coherence: {len(coh_rows)} type strains, {len(pair_rows)} pairs (workers={WORKERS}) "
          f"-> {os.path.basename(PAIRS_OUT)} + {os.path.basename(COHERENCE_OUT)}")
    print(f"  coherent_ge97=False: {len(incoherent)} {incoherent}")
    print(f"  incomplete coverage: {len(incomplete)} type strains (reason in note)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
