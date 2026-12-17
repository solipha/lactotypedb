#!/usr/bin/env python3
"""The three tables to open first: the type strains, the genomes, and what each amplicon region tells apart.

`type_strains.csv` joins what the other tables hold for each type strain: its name and synonyms, its
16S rRNA gene sequence with the source of it, its type genome, and how many other genomes of the
species there are.

`genomes.csv` places each genome assembly of the family. NCBI compares every assembly with the type
genomes by average nucleotide identity (ANI) and publishes the closest one, with the part of each
genome the alignment covers (ANI_report_prokaryotes.txt). The table carries NCBI's values and NCBI's own
terms for the result, and names the closest type genome by LPSN. It gives no verdict of its own and
renames nothing. `species` is the LPSN name of what NCBI files the assembly under, whatever its ANI says.

`species_by_region.csv` gives, for each species and amplicon region, the number of positions at which its type
strain differs from the closest other species. It counts them between the sequences of `regions/`, so it holds
for any classifier.

The ANI between type strains is in `tables/ani_between_type_strains.csv`, computed with fastANI
(src/ani.py), because NCBI's report gives one closest type genome per assembly.

Run as a stage: `bash src/run.sh genomes` (it also runs inside `run.sh pipeline`, after `ani`).
"""
from __future__ import annotations

import collections
import itertools
import os
import re
import sys

import pandas as pd
from Bio import Align

import checks  # noqa: F401  -- registers the checks run below
import emit
import lib
import schemas
import snapshot
import sources
import version

NO_VALUE = ("", "na")

# The columns of genomes.csv that are NCBI's values, and the column of its report each one is.
FROM_REPORT = {
    "ncbi_type_category": "assembly-type-category",
    "closest_ncbi_name": "best-match-species-name", "ani": "best-match-type-ANI",
    "coverage": "best-match-type-qcoverage", "type_genome_coverage": "best-match-type-scoverage",
    "ani_to_own_species": "declared-type-ANI", "own_species_coverage": "declared-type-qcoverage",
    "ncbi_match_status": "best-match-status", "ncbi_taxonomy_check": "taxonomy-check-status",
}


def species_of(codes, synonyms) -> dict[str, str]:
    """lpsn_id -> the species of each name, under its current genus. LPSN holds Lactobacillus casei subsp.
    pseudoplantarum as a correct name, whose species is now Lacticaseibacillus casei."""
    now = {r["syn_name"]: r["correct_name"] for r in synonyms
           if r["relation"] == "homotypic" and len(r["syn_name"].split()) == len(r["correct_name"].split()) == 2
           and r["syn_name"].split()[0] != r["correct_name"].split()[0]}
    names = {c["lpsn_id"]: c["name"].split(" subsp. ")[0] for c in codes}
    return {i: now.get(n, n) for i, n in names.items()}


def identity(a: str, b: str) -> float:
    """The identity of two sequences in %, from the first to the last base both hold. A base that one of them leaves
    open (N and the other IUPAC codes) counts as no difference, as in species_by_region.csv."""
    def same(p, q):
        return p == q or (p != "-" and q != "-" and not (p in "ACGT" and q in "ACGT"))
    x, y = emit.overlap(a, b)
    return 100 * sum(map(same, x, y)) / len(x) if x else 0.0


def identities(t) -> dict[str, str]:
    """lpsn_id -> the identity of each sequence from a genome to the 16S record LPSN names for the type strain."""
    record = {h.split()[0].split(".")[0]: s.upper() for h, s in lib.read_fasta(snapshot.path("nucleotide"))}
    named = {c["lpsn_id"]: record.get(c["lpsn_16s_accession"].split(".")[0]) for c in t["codes"]}
    seq = {h.split("|lpsn=")[1].split("|")[0]: s for h, s in lib.read_fasta(f"{snapshot.OUT}/lactotypedb.fasta")}
    return {i: f"{identity(seq[i], named[i]):.2f}"
            for i in (r["lpsn_id"] for r in t["representatives"] if r["source"] == "genome") if named[i]}


def genome_rows(assemblies, ledger, type_genomes, species, report, idx) -> list[dict]:
    """One row per assembly. species: lpsn_id -> current species name."""
    label = {r["accession"]: r for r in ledger}
    listed = {lib.accession_core(a["accession"]): a["accession"] for a in assemblies}
    type_of = {lib.accession_core(r["accession"]): (r["accession"], species[r["lpsn_id"]]) for r in type_genomes}

    def closest_species(row) -> tuple[str, str]:
        core_acc = row["best-match-type-assembly"]
        if core_acc in NO_VALUE or not lib.is_accession(core_acc):
            return "", ""
        hit = type_of.get(lib.accession_core(core_acc))
        if hit:
            return hit
        # A type assembly the build does not list, such as one of a heterotypic synonym: by its name.
        name = sources.parse_organism(row["best-match-species-name"]) or ""
        code = idx.lookup_name(name)[1] if name else None
        return listed.get(lib.accession_core(core_acc), core_acc), species.get(str(code), "") if code is not None else ""

    out = []
    val = lambda r, k: "" if r.get(k, "") in NO_VALUE else r[k]        # noqa: E731
    for a in assemblies:
        led, r = label[a["accession"]], report.get(lib.accession_core(a["accession"]), {})
        acc, close = closest_species(r) if r else ("", "")
        out.append({
            "accession": a["accession"], "genbank_accession": a["genbank_accession"],
            "ncbi_name": a["organism_raw"], "label": led["label"],
            "ncbi_type_category": val(r, "assembly-type-category"),
            "species": species.get(led["lpsn_id"], ""),
            "closest_type_genome": acc, "closest_species": close,
            "closest_ncbi_name": val(r, "best-match-species-name"), "ani": val(r, "best-match-type-ANI"),
            "coverage": val(r, "best-match-type-qcoverage"),
            "type_genome_coverage": val(r, "best-match-type-scoverage"),
            "ani_to_own_species": val(r, "declared-type-ANI"),
            "own_species_coverage": val(r, "declared-type-qcoverage"),
            "ncbi_match_status": val(r, "best-match-status"),
            "ncbi_taxonomy_check": val(r, "taxonomy-check-status"),
            "assembly_status": a["assembly_status"],
        })
    return out


def closest_type_strain(pairs) -> dict[str, tuple]:
    """lpsn_id -> (name of the type strain with the highest ANI to it, that ANI, the coverage of its own
    genome, the coverage of the other). The ANI of a pair is the lower of the two directions, the rule
    of ani_type_genome_pairs. A tie goes to the lower LPSN id."""
    best: dict[str, tuple] = {}
    for p in pairs:
        if not p["ani_min"]:
            continue
        for me, other in (("a", "b"), ("b", "a")):
            key = (-float(p["ani_min"]), int(p[f"lpsn_id_{other}"]))
            got = (p[f"name_{other}"], p["ani_min"], p[f"coverage_{me}"], p[f"coverage_{other}"])
            if p[f"lpsn_id_{me}"] not in best or key < best[p[f"lpsn_id_{me}"]][0]:
                best[p[f"lpsn_id_{me}"]] = (key, got)
    return {i: got for i, (_key, got) in best.items()}


def missing_genome_reason(genomes_of, quarantined, misfiled=()) -> str:
    """Why a type strain has no type genome. genomes_of: its rows of type_genomes.csv. misfiled: the rows of genomes.csv of
    the genomes NCBI flags for it that are of another type strain."""
    if not genomes_of and misfiled:
        return "; ".join(f"the genome NCBI flags as its type material, {g['accession']}, is one of another type strain: "
                         f"{g['ani']}% ANI to {g['closest_type_genome']}, {g['closest_species']}" for g in misfiled)
    if not genomes_of:
        return "NCBI holds no genome flagged as type material of this name"
    left = [r for r in genomes_of if r["passes_mimag"] != "false"]
    if not left:
        return "no genome has at least 90% completeness and at most 5% contamination (CheckM): " + "; ".join(
            f"{r['accession']} ({r['checkm_completeness']}%, {r['checkm_contamination']}%)"
            for r in sorted(genomes_of, key=lambda r: -float(r["checkm_completeness"] or 0)))
    if all(r["accession"] in quarantined for r in left):
        return "set aside for a 16S copy from outside the family (tables/qc_contaminated_genomes.csv)"
    raise lib.LactoError(f"{genomes_of[0]['name']} has an admitted type genome and no representative")


def type_strain_rows(codes, t, species, genomes, identity_of, idx) -> list[dict]:
    """One row per type strain. t: table name -> its rows. identity_of: identities(t)."""
    by = lambda n: {r["lpsn_id"]: r for r in t[n]}                     # noqa: E731
    seq, led, rep = by("representatives"), by("database_ledger"), by("representative_genome")
    at_ncbi = {g["accession"]: g for g in genomes}
    n_type = collections.Counter(r["lpsn_id"] for r in t["type_genomes"])
    filed = [g for g in genomes if g["label"] == "non_type"]
    n_filed = collections.Counter(g["species"] for g in filed)
    n_ok = collections.Counter(g["species"] for g in filed if g["ncbi_taxonomy_check"] == "OK")
    near = closest_type_strain(t["ani_between_type_strains"])
    quarantined = {r["accession"] for r in t["qc_contaminated_genomes"]}
    own = collections.defaultdict(list)
    for r in t["type_genomes"]:
        own[r["lpsn_id"]].append(r)
    misfiled = collections.defaultdict(list)
    for r in t["genome_ledger"]:
        if r["reason"] == schemas.OTHER_STRAIN_REASON:
            misfiled[r["lpsn_id"]].append(at_ncbi[r["accession"]])
    syn, regions = collections.defaultdict(list), collections.defaultdict(set)
    name_of = {c["lpsn_id"]: c["name"] for c in codes}
    for r in t["synonyms"]:
        # synonyms.csv also leads a correct species name to its type subspecies, and lists a name LPSN holds
        # twice. Neither is a synonym of the type strain's name.
        if r["syn_status_kind"] != "correct name" and r["syn_name"] != name_of.get(r["correct_lpsn_id"]):
            syn[r["correct_lpsn_id"]].append(r["syn_name"])
    for r in t["fallback_regions"]:
        if r["admitted"] == "true":
            regions[r["lpsn_id"]].add(r["region"])
    out = []
    for c in codes:
        i = c["lpsn_id"]
        s, g = seq.get(i, {}), at_ncbi[rep[i]["accession"]] if i in rep else {}
        out.append({
            "lpsn_id": i, "name": c["name"], "rank": c["rank"], "species": species[i],
            "type_strain": c["type_strain_names"], "synonyms": ";".join(lib.stable_sorted(syn[i])),
            "has_16s": "yes" if s else "no", "source_16s": s.get("source", ""),
            "accession_16s": s.get("source_accession", ""), "locus_16s": s.get("locus", ""),
            "length_16s": s.get("length", ""), "identity_to_lpsn_16s": identity_of.get(i, ""),
            "missing_16s_reason": "" if s else led[i]["reason"],
            "regions_recovered": ";".join(lib.stable_sorted(regions[i])),
            "type_genome": g.get("accession", ""), "type_genome_status": g.get("assembly_status", ""),
            "type_genome_category": g.get("ncbi_type_category", ""),
            "missing_type_genome_reason": "" if g else missing_genome_reason(own[i], quarantined, misfiled[i]),
            "closest_type_strain": near.get(i, ("",) * 4)[0], "ani_to_closest": near.get(i, ("",) * 4)[1],
            "coverage_of_type_genome": near.get(i, ("",) * 4)[2], "coverage_of_closest": near.get(i, ("",) * 4)[3],
            "n_type_genomes": str(n_type[i]), "n_other_genomes": str(n_filed[species[i]]),
            "n_other_genomes_ncbi_ok": str(n_ok[species[i]]),
            "lpsn_page": idx.recs[int(i)].get("lpsn_address", ""),
        })
    return out


# The number of edits that turn one sequence into another. A base a record leaves ambiguous counts as none.
_edits = Align.PairwiseAligner(mode="global", match_score=0, mismatch_score=-1, open_gap_score=-1, extend_gap_score=-1)
_edits.wildcard = "N"


def region_sequences(species_of_name: dict[str, str]) -> dict[str, dict[str, set[str]]]:
    """region -> species -> its sequences there: the deposited records cut to the region, and the inserts recovered
    for the type strains without a full sequence (src/fallback.py)."""
    out = {}
    for region in lib.stable_sorted(f.removesuffix(".fasta") for f in os.listdir(f"{snapshot.OUT}/regions/reference")):
        seqs = collections.defaultdict(set)
        for d in ("reference", "fallback"):
            for head, s in lib.read_fasta(f"{snapshot.OUT}/regions/{d}/{region}.fasta"):
                seqs[species_of_name[lib.fasta_name(head)]].add(re.sub("[^ACGT]", "N", s.upper()))
        out[region] = dict(seqs)
    return out


def region_rows(region: str, seqs: dict[str, set[str]], species: list[str]) -> list[dict]:
    """One row per species: the closest other species in the region, and the differences to it."""
    owners = collections.defaultdict(set)
    for sp, ss in seqs.items():
        for s in ss:
            owners[s].add(sp)
    closest: dict[str, tuple[int, set]] = {}
    for x, y in itertools.combinations_with_replacement(lib.stable_sorted(owners), 2):
        d = 0 if x == y else int(-_edits.score(x, y))
        for a, b in itertools.product(owners[x], owners[y]):
            for me, other in ((a, b), (b, a)):
                if me != other and d <= closest.get(me, (d,))[0]:
                    tied = closest[me][1] if me in closest and closest[me][0] == d else set()
                    closest[me] = (d, tied | {other})
    return [{"species": sp, "region": region, "differences": str(closest[sp][0]) if sp in closest else "",
             "closest_species": ";".join(lib.stable_sorted(closest[sp][1])) if sp in closest else ""} for sp in species]


def write_readme(build_id: str, date: str, n_strains: int, n_genomes: int, regions: list[dict]) -> None:
    """README.md beside the tables: which release they are, how well each region tells the species apart, and
    what each column of the main tables holds."""
    lines = [f"# LactoTypeDB {build_id}", "",
             f"Built from LPSN, NCBI and INSDC data accessed on {date}. {n_strains} type strains, {n_genomes:,} genome",
             "assemblies. An empty cell means that there is no value.", "",
             "## How well each amplicon region tells the species apart", "",
             "| Region | Species compared | with a sequence of their own | with the sequence of another species |",
             "|---|---|---|---|"]
    for region, rows in itertools.groupby(regions, key=lambda r: r["region"]):
        d = [int(r["differences"]) for r in rows if r["differences"]]
        lines.append(f"| {region} | {len(d)} | {sum(x > 0 for x in d)} | {sum(x == 0 for x in d)} |")
    n_species = len({r["species"] for r in regions})
    lines += ["", f"The release holds {n_species} species. A species is left out where its 16S sequence begins or ends inside the region, as",
              "nearly all of those left out at V1-V2 and V1-V3 do, or differs from a primer at more than one position. At V6 that is",
              "the primer 1046R, so a study with this primer may miss them too. The comparison is between type strains. Strains of",
              "one species differ too, so species a few positions apart can still be confused. `species_by_region.csv` names the",
              "closest species and the number of differences.", ""]
    for name, sch, what in (("type_strains.csv", schemas.TYPE_STRAINS, "One row per type strain."),
                            ("genomes.csv", schemas.GENOMES, "One row per genome assembly of the family at NCBI."),
                            ("species_by_region.csv", schemas.SPECIES_BY_REGION, "One row per species and amplicon region."),
                            ("tables/ani_between_type_strains.csv", schemas.ANI_BETWEEN_TYPE_STRAINS,
                             f"One row per pair of type genomes that fastANI {version.FASTANI_VERSION} reports, at its default settings. A pair "
                             "without a row shares too little of its genomes, or is too far apart, for fastANI to give a value.")):
        lines += [f"## {name}", "", what, "", "| Column | What it holds |", "|---|---|"]
        lines += [f"| `{c}` | {schemas.COLUMN_TEXT[sch.name][c]} |" for c in sch.columns] + [""]
    with open(f"{snapshot.OUT}/README.md", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines).rstrip("\n") + "\n")


def main() -> int:
    lib.assert_deterministic_env()
    lib.provenance(lib)
    names = ("codes", "synonyms", "assemblies", "genome_ledger", "type_genomes", "representatives",
             "database_ledger", "representative_genome", "fallback_regions", "ani_between_type_strains",
             "qc_contaminated_genomes")
    t = {n: lib.read_table(f"{snapshot.TABLES}/{n}.csv").to_dict("records") for n in names}
    idx = sources.LpsnIndex(sources.load_lpsn(snapshot.path("lpsn")))
    species = species_of(t["codes"], t["synonyms"])

    src = snapshot.optional("ncbi_ani")
    if src is None:
        print("this snapshot holds no ANI report (it predates the source); genomes.csv carries no ANI value")
    report = sources.read_ani_report(src.path) if src else {}
    genomes = genome_rows(t["assemblies"], t["genome_ledger"], t["type_genomes"], species, report, idx)
    lib.run_check("genomes_table_holds_every_assembly",
                  ([a["accession"] for a in t["assemblies"]], [g["accession"] for g in genomes]))
    if src:
        lib.run_check("genomes_table_carries_the_report",
                      ({lib.accession_core(g["accession"]): tuple(g[k] for k in FROM_REPORT) for g in genomes},
                       {c: tuple("" if r[k] in NO_VALUE else r[k] for k in FROM_REPORT.values())
                        for c, r in report.items()}))
    h = lib.write_table(pd.DataFrame(genomes, columns=list(schemas.GENOMES.columns)),
                        f"{snapshot.OUT}/genomes.csv", schemas.GENOMES)
    print(f"genomes.csv  {len(genomes)} assemblies  sha256 {h[:16]}")
    for k, n in sorted(collections.Counter(g["ncbi_match_status"] or "(no value)" for g in genomes).items()):
        print(f"    {k:<30} {n}")

    strains = type_strain_rows(t["codes"], t, species, genomes, identities(t), idx)
    lib.run_check("type_strains_table_holds_every_code",
                  ([c["lpsn_id"] for c in t["codes"]], {r["lpsn_id"] for r in t["representatives"]}, strains))
    h = lib.write_table(pd.DataFrame(strains, columns=list(schemas.TYPE_STRAINS.columns)),
                        f"{snapshot.OUT}/type_strains.csv", schemas.TYPE_STRAINS)
    print(f"type_strains.csv  {len(strains)} type strains  sha256 {h[:16]}")

    every = lib.stable_sorted(set(species.values()))
    regions = [r for region, seqs in region_sequences({c["name"]: species[c["lpsn_id"]] for c in t["codes"]}).items()
               for r in region_rows(region, seqs, every)]
    h = lib.write_table(pd.DataFrame(regions, columns=list(schemas.SPECIES_BY_REGION.columns)),
                        f"{snapshot.OUT}/species_by_region.csv", schemas.SPECIES_BY_REGION)
    print(f"species_by_region.csv  {len(regions)} rows  sha256 {h[:16]}")
    write_readme(snapshot.BUILD_ID, snapshot.snapshot_date(), len(strains), len(genomes), regions)
    return 0


if __name__ == "__main__":
    sys.exit(main())
