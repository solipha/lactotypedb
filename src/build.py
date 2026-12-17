#!/usr/bin/env python3
"""Regenerate every table and the FASTA from the frozen snapshot. No network, no credentials.

    bash src/run.sh build tables

Assert first, write second. Every quantity is printed; no quantity is asserted against a
number copied from a previous run.
"""

from __future__ import annotations

import collections
import sys

import pandas as pd

import checks  # noqa: F401  -- importing registers (and proves) every check
import lib
import schemas
import snapshot
import sources

# The two sources and the output location come from snapshot.py, which reads the accession
# date the acquisition step stamped into CURRENT.json. No date is hard-coded here.
TABLES = snapshot.TABLES


def _s(x) -> str:
    return "" if x is None else str(x)


def _b(x: bool) -> str:
    return "true" if x else "false"


def build_tables() -> dict[str, pd.DataFrame]:
    lib.assert_deterministic_env()
    lib.provenance(lib)
    lib.provenance(sources)

    lpsn_src, asm_src = snapshot.source("lpsn"), snapshot.source("assembly")
    lpsn = sources.load_lpsn(lpsn_src.path)
    asm = sources.load_assemblies(asm_src.path)
    print(f"\nsnapshot {snapshot.snapshot_date()}")
    print(f"LPSN {lpsn_src.date}: {len(lpsn)} records    "
          f"NCBI assembly {asm_src.date}: {len(asm)} records")

    idx = sources.LpsnIndex(lpsn)
    print(f"live autonyms collapsed onto their parent species: {len(idx.alias_parent_to_autonym)}")
    print(f"in-scope codes (validly published, correct name, species/subspecies): {len(idx.in_scope)}")

    by_cat = collections.Counter(r["category"] for r in idx.in_scope.values())
    print(f"    by rank: {dict(sorted(by_cat.items()))}")

    # ---------------------------------------------------------------- codes
    autonym_of = {a: p for p, a in idx.alias_parent_to_autonym.items()}
    codes_rows = []
    for cid, r in idx.in_scope.items():
        pid = autonym_of.get(cid)
        codes_rows.append(
            {
                "lpsn_id": _s(cid),
                "name": r["full_name"],
                "rank": r["category"],
                "genus": r["monomial"],
                "species_epithet": _s(r.get("species_epithet")),
                "subspecies_epithet": _s(r.get("subspecies_epithet")),
                "is_autonym": _b(sources.is_autonym(r)),
                "alias_lpsn_id": _s(pid),
                "alias_name": lpsn[pid]["full_name"] if pid else "",
                "lpsn_status": r["lpsn_taxonomic_status"],
                "nomenclatural_status": r["nomenclatural_status"],
                "type_strain_names": ";".join(lib.stable_sorted(sources.type_strain_names(r))),
                "lpsn_16s_accession": idx.lpsn_16s(cid),
            }
        )
    codes = pd.DataFrame(codes_rows, columns=list(schemas.CODES.columns))

    n_mol = int((codes["lpsn_16s_accession"] != "").sum())
    print(f"codes with an LPSN 16S accession: {n_mol} / {len(codes)}")

    # ---------------------------------------------------------------- synonyms
    syn_rows = []
    # A record with no category is neither a species nor a subspecies here, so it is left out of
    # the synonyms table. It is counted and named, so the omission shows in the build log.
    no_category = lib.stable_sorted((i, r.get("full_name")) for i, r in lpsn.items() if not r.get("category"))
    print(f"LPSN records with no category, left out of the synonyms table: {len(no_category)}"
          + (f", e.g. {no_category[:5]}" if no_category else ""))
    for i, r in lpsn.items():
        if r.get("category") not in ("species", "subspecies"):
            continue
        res = idx.resolve(i)
        final = idx.canonical(res.terminal_id) if res.in_snapshot else None
        if final == i:
            continue  # this record is the code
        if not res.in_snapshot:
            rel, cname, cid = "out_of_family", "", ""
        elif final not in idx.in_scope:
            # Its correct name exists, in this family, but is not a code (e.g. the
            # illegitimate Lacticaseibacillus zeae). Distinct from 'undetermined', which
            # means the comparison could not be made at all.
            rel, cname, cid = "out_of_scope", lpsn[res.terminal_id]["full_name"], ""
        else:
            c = idx.in_scope[final]
            ts_s, ts_c = sources.type_strain_names(r), sources.type_strain_names(c)
            if not ts_s or not ts_c:
                rel = "undetermined"
            elif ts_s & ts_c:
                rel = "homotypic"
            else:
                rel = "heterotypic"
            cname, cid = c["full_name"], _s(final)
        shared = (
            ";".join(
                lib.stable_sorted(
                    sources.type_strain_names(r) & sources.type_strain_names(idx.in_scope[final])
                )
            )
            if cid
            else ""
        )
        syn_rows.append(
            {
                "syn_lpsn_id": _s(i),
                "syn_name": r["full_name"],
                "syn_status_kind": sources.status_kind(r),
                "correct_lpsn_id": cid,
                "correct_name": cname,
                "relation": rel,
                "hops": _s(res.hops),
                "shared_type_strains": shared,
            }
        )
    synonyms = pd.DataFrame(syn_rows, columns=list(schemas.SYNONYMS.columns))
    print(f"\nsynonym records: {len(synonyms)}")
    print(f"    relation: {dict(sorted(collections.Counter(synonyms['relation']).items()))}")

    # ---------------------------------------------------------------- assemblies + ledger
    verdicts = [sources.classify(a, idx) for a in asm]  # computed once; reused below
    ani_src = snapshot.optional("ncbi_ani")
    misfiled = sources.genomes_of_another_strain(
        [(a["AssemblyAccession"], v.lpsn_id) for a, v in zip(asm, verdicts) if v.label == "type"],
        sources.read_ani_report(ani_src.path) if ani_src else {})
    verdicts = [sources.Verdict("non_type", schemas.OTHER_STRAIN_REASON, v.lpsn_id, v.relation)
                if v.label == "type" and lib.accession_core(a["AssemblyAccession"]) in misfiled else v for a, v in zip(asm, verdicts)]
    asm_rows, ledger_rows, type_rows = [], [], []
    removed_by_name, removed_by_enum, undetermined = [], [], []
    for a, v in zip(asm, verdicts):
        syn = a.get("Synonym") or {}
        acc = a["AssemblyAccession"]
        asm_rows.append(
            {
                "accession": acc,
                "accession_core": lib.accession_core(acc),
                "genbank_accession": _s(syn.get("Genbank")),
                "refseq_accession": _s(syn.get("RefSeq")),
                "organism_raw": a["Organism"],
                "parsed_name": _s(sources.parse_organism(a["Organism"])),
                "taxid": _s(a["Taxid"]),
                "species_taxid": _s(a["SpeciesTaxid"]),
                "from_type_raw": a["FromType"],
                "from_type_class": sources.from_type_class(a["FromType"]),
                "assembly_status": a["AssemblyStatus"],
                "contig_n50": _s(a["ContigN50"]),
                "refseq_category": a["RefSeq_category"],
            }
        )
        lib.enum_value(v.reason, schemas.LEDGER_REASON, "ledger reason")
        ledger_rows.append(
            {
                "accession": acc,
                "label": v.label,
                "lpsn_id": _s(v.lpsn_id) if v.lpsn_id else "",
                "name": idx.in_scope[v.lpsn_id]["full_name"] if v.lpsn_id else "",
                "reason": v.reason,
            }
        )
        if v.label == "type":
            type_rows.append(
                {
                    "lpsn_id": _s(v.lpsn_id),
                    "name": idx.in_scope[v.lpsn_id]["full_name"],
                    "accession": acc,
                    "from_type_raw": a["FromType"],
                    "filed_under_name": _s(sources.parse_organism(a["Organism"])),
                    "filed_under_lpsn_id": _s(min(idx.lookup_name(sources.parse_organism(a["Organism"]))[0])),
                    "relation_to_name": v.relation,
                    "checkm_completeness": _s(a.get("CheckmCompleteness", "")),
                    "checkm_contamination": _s(a.get("CheckmContamination", "")),
                    "passes_mimag": sources.passes_mimag(a.get("CheckmCompleteness", ""),
                                                         a.get("CheckmContamination", "")),
                }
            )
        if v.reason == schemas.HET_NAME_REASON:
            removed_by_name.append((acc, sources.parse_organism(a["Organism"]), idx.in_scope[v.lpsn_id]["full_name"]))
        if v.reason == schemas.HET_ENUM_REASON:
            removed_by_enum.append(acc)
        if v.relation == "undetermined":
            undetermined.append((acc, sources.parse_organism(a["Organism"])))

    assemblies = pd.DataFrame(asm_rows, columns=list(schemas.ASSEMBLIES.columns))
    genome_ledger = pd.DataFrame(ledger_rows, columns=list(schemas.GENOME_LEDGER.columns))
    type_genomes = pd.DataFrame(type_rows, columns=list(schemas.TYPE_GENOMES.columns))

    print(f"\ngenome_ledger labels: {dict(sorted(collections.Counter(genome_ledger['label']).items()))}")
    print("ledger reasons:")
    for r, n in sorted(collections.Counter(genome_ledger["reason"]).items(), key=lambda x: -x[1]):
        print(f"    {n:>6}  {r}")

    print(f"\nheterotypic-NAME filter removed {len(removed_by_name)} assemblies:")
    for acc, filed, correct in lib.stable_sorted(removed_by_name):
        print(f"    {acc}  filed under {filed!r}, would have been type of {correct!r}")
    print(f"heterotypic-ENUM filter removed {len(removed_by_enum)} assemblies (disjoint set: "
          f"{len(set(removed_by_enum) & {a for a, _, _ in removed_by_name})} overlap)")
    print(f"genomes of another type strain than the one they are filed for: {len(misfiled)}")
    for core, other in misfiled.items():
        print(f"    {core}  is a genome of the type strain of {other}")
    if undetermined:
        print(f"abstained (no type strain names to compare): {len(undetermined)}")
        for acc, n in lib.stable_sorted(undetermined)[:10]:
            print(f"    {acc}  {n!r}")

    # Where did every assembly bearing a type enum end up? Nothing may vanish.
    print("\naccounting: from_type_class x label")
    accounting = collections.Counter((sources.from_type_class(a["FromType"]), v.label)
                                     for a, v in zip(asm, verdicts))
    for (cls, lab), n in sorted(accounting.items()):
        print(f"    {n:>6}  {cls:<26} -> {lab}")
    print("  fate of the assemblies bearing a type enum:")
    tfate = collections.Counter(v.reason for a, v in zip(asm, verdicts) if sources.from_type_class(a["FromType"]) == "type")
    for r, n in sorted(tfate.items(), key=lambda x: -x[1]):
        print(f"    {n:>6}  {r}")
    print(f"    {sum(tfate.values()):>6}  TOTAL type-enum assemblies")

    # ------------------------------------------------------------ type-genome admission (diagnostic)
    # The CheckM MIMAG admission gate: a genome CheckM confirms below standard is not admitted
    # and its code falls back down the ladder; a genome with no CheckM value is admitted but
    # ranked worst, so a confirmed-good genome replaces it (sources.rank_type_genome). The
    # representative_genome table itself is selected in `emit`, downstream of the operon
    # coherence screen, so a contaminated assembly is never named representative.
    tg = collections.defaultdict(list)
    for a, v in zip(asm, verdicts):
        if v.label == "type":
            tg[v.lpsn_id].append(a)

    def _admitted(a) -> bool:
        return sources.genome_admitted(sources.passes_mimag(
            a.get("CheckmCompleteness", ""), a.get("CheckmContamination", "")))

    admitted = {cid: [a for a in recs if _admitted(a)] for cid, recs in tg.items()}
    admitted = {cid: recs for cid, recs in admitted.items() if recs}

    all_type = [a for a, v in zip(asm, verdicts) if v.label == "type"]
    mimag = collections.Counter(
        sources.passes_mimag(a.get("CheckmCompleteness", ""), a.get("CheckmContamination", "")) for a in all_type)
    print(f"\ntype-genome CheckM MIMAG admission (>= {sources.MIMAG_MIN_COMPLETENESS}% compl, "
          f"<= {sources.MIMAG_MAX_CONTAMINATION}% contam): {dict(sorted(mimag.items()))}")
    lost = lib.stable_sorted(idx.in_scope[c]["full_name"] for c in set(tg) - set(admitted))
    print(f"codes whose EVERY type genome fails MIMAG -> CheckM-driven fallback: {len(lost)}")
    for n in lost:
        print(f"    {n}")
    mult = collections.Counter(len(v) for v in admitted.values())
    print(f"codes with >=1 admitted type genome: {len(admitted)} / {len(idx.in_scope)}")
    print(f"    admitted type genomes per code: {dict(sorted(mult.items()))}")
    nofall = sorted(idx.in_scope[c]["full_name"] for c in set(idx.in_scope) - set(admitted))
    print(f"codes with no admitted type genome (LPSN 16S / RefSeq NR_ fallback): {len(nofall)}")
    for n in nofall:
        cid = next(c for c in idx.in_scope if idx.in_scope[c]["full_name"] == n)
        print(f"    {n:<48} LPSN 16S = {idx.lpsn_16s(cid) or '(none)'}")

    # ---------------------------------------------------------------- checks, on real data
    print("\n" + "=" * 78)
    print("invariants, on the real artefact:")
    autonym_pairs = [
        (
            lpsn[a]["full_name"],
            lpsn[p]["full_name"],
            bool(sources.type_strain_names(lpsn[a]) & sources.type_strain_names(lpsn[p])),
        )
        for p, a in lib.stable_sorted(idx.alias_parent_to_autonym.items())
    ]
    to_run = [
        ("type_genomes_share_the_type_strain", [
            (r["accession"], r["filed_under_name"],
             set().union(*(sources.type_strain_names(lpsn[i]) for i in idx.lookup_name(r["filed_under_name"])[0])),
             sources.type_strain_names(lpsn[int(r["lpsn_id"])])) for r in type_rows]),
        ("no_heterotypic_enum_in_type_set", type_rows),
        ("type_set_carries_only_type_enum", type_rows),
        ("ledger_labels_every_assembly", ({a["AssemblyAccession"] for a in asm}, set(genome_ledger["accession"]))),
        ("ledger_rows_carry_their_code", (genome_ledger.to_dict("records"),
                                          {_s(i): r["full_name"] for i, r in idx.in_scope.items()})),
        ("type_genomes_name_an_in_scope_code", ({int(r["lpsn_id"]) for r in type_rows}, set(idx.in_scope))),
        ("autonym_shares_parent_type", autonym_pairs),
    ]
    for name, data in to_run:
        lib.run_check(name, data)
        print(f"    PASS  {name}")

    # ---------------------------------------------------------------- write, second
    print("\nwriting tables:")
    out = {
        "codes": (codes, schemas.CODES),
        "synonyms": (synonyms, schemas.SYNONYMS),
        "assemblies": (assemblies, schemas.ASSEMBLIES),
        "type_genomes": (type_genomes, schemas.TYPE_GENOMES),
        "genome_ledger": (genome_ledger, schemas.GENOME_LEDGER),
    }
    for name, (df, sch) in out.items():
        h = lib.write_table(df, f"{TABLES}/{name}.csv", sch)
        print(f"    {name:<24} {len(df):>6} rows   sha256 {h[:16]}")
    return {k: v[0] for k, v in out.items()}


def main(argv: list[str]) -> int:
    stage = argv[0] if argv else "tables"
    if stage == "tables":
        build_tables()
        return 0
    print(f"unknown stage {stage!r}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
