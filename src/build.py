#!/usr/bin/env python3
"""Regenerate every table and the FASTA from the frozen snapshot. No network, no credentials.

    bash src/run.sh build tables

Assert first, write second. Every quantity is printed; no quantity is asserted against a
number copied from a previous run.
"""

from __future__ import annotations

import collections
import os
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
                "lpsn_16s_accession": sources.lpsn_16s(r),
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
    # The data of the heterotypic_name_* checks of checks.py. `het_names` holds the heterotypic
    # synonym names derived from the synonyms table and the LPSN index. Each LPSN record of such a
    # name has a synonyms-table row, and the name equals the record's genus and epithets, joined
    # with "subsp." before a subspecies epithet. The name test reads the LPSN fields and does not
    # call sources.parse_organism. A probe is classified under the name parse_organism returns.
    # A probe the rule does not remove, or removes under a correct name other than the one its name
    # resolves to, is kept, and heterotypic_name_rule_removes_every_probe stops the build. The records
    # resolve to one terminal record, because lookup_name raises LactoError on a name whose records
    # resolve to more than one. At least one row is heterotypic and the rest are heterotypic or
    # undetermined. A row is heterotypic when its record and the correct name both have type strain
    # names and share none, and sources.classify applies the same test to the union of the type
    # strain names of the name's records. A name with a heterotypic row that fails one of these
    # conditions is printed with the first condition it fails. `het_forms` maps each such name to
    # itself and, for a species name, maps its autonym trinomial to it where LPSN holds no record of
    # the trinomial, because sources.lookup_name folds that trinomial onto the species. `expected`
    # holds the assemblies whose FromType is a type value and which are filed under one of these
    # forms, with the correct name. Each probe copies the first type-material record of this snapshot
    # and files it under one such form, once for each type FromType value without a strain string
    # and, where a type-material assembly of the snapshot carries one, again with it appended.
    def lpsn_form(i):
        r = idx.recs[i]
        keys = ["monomial", "species_epithet"] + (["subspecies_epithet"] if r.get("category") == "subspecies" else [])
        vals = [r.get(k) for k in keys]
        if not all(isinstance(v, str) and v for v in vals):
            return None
        return " ".join(vals[:2] + (["subsp.", vals[2]] if len(vals) == 3 else []))

    def het_name_problem(n, rs):
        ids = idx.name2ids.get(n, ())
        if len(rs) < len(ids):
            return "an LPSN record of the name has no synonyms-table row"
        if len(rs) > len(ids):
            return "a synonyms-table row of the name matches no LPSN record by name"
        if not all(r["relation"] in ("heterotypic", "undetermined") for r in rs):
            return "a row of the name is neither heterotypic nor undetermined"
        if len({idx.resolve(i).terminal_id for i in ids}) != 1:
            return "the records of the name resolve to more than one terminal record"
        if not all(lpsn_form(i) == n for i in ids):
            return "an LPSN record's genus and epithets are absent, not text, or do not give the name"
        return None

    rows_by_name = collections.defaultdict(list)
    for s in synonyms.to_dict("records"):
        rows_by_name[s["syn_name"]].append(s)
    het_names, left_out = {}, []
    for n, rs in rows_by_name.items():
        if not any(r["relation"] == "heterotypic" for r in rs):
            continue
        problem = het_name_problem(n, rs)
        if problem is None:
            het_names[n] = next(r for r in rs if r["relation"] == "heterotypic")
        else:
            left_out.append((n, problem))
    het_forms = {}
    for n in het_names:
        het_forms[n] = n
        w = n.split()
        aut = f"{w[0]} {w[1]} subsp. {w[1]}" if len(w) == 2 else None
        if aut and aut not in idx.name2ids and sources.fold_autonym(aut) == n:
            het_forms[aut] = n
    expected = {}
    for a in asm:
        n = sources.parse_organism(a["Organism"])
        if sources.from_type_class(a["FromType"]) == "type" and n in het_forms:
            h = het_names[het_forms[n]]
            expected[a["AssemblyAccession"]] = (n, h["correct_lpsn_id"], h["correct_name"])
    het_ledger = {
        r["accession"]: (r["label"], r["lpsn_id"], r["name"])
        for r in genome_ledger[genome_ledger["reason"] == schemas.HET_NAME_REASON].to_dict("records")
    }
    type_hits = lib.stable_sorted(
        (r["accession"], r["filed_under_name"]) for r in type_genomes.to_dict("records")
        if r["filed_under_name"] in het_forms
    )
    type_values = [ft for ft, c in schemas.FROM_TYPE.items() if c == "type"]
    template = next((a for a in asm if sources.from_type_class(a["FromType"]) == "type"), None)
    strain = ""
    for a in asm:
        n = sources.parse_organism(a["Organism"])
        rest = a["Organism"][len(n):].strip() if n and a["Organism"].startswith(n) else ""
        if sources.from_type_class(a["FromType"]) == "type" and rest and rest != "(firmicutes)":
            strain = " " + rest
            break
    probes = []
    if template is not None:
        for f, n in het_forms.items():
            s = het_names[n]
            for ft in type_values:
                for form in [f] + ([f + strain] if strain else []):
                    v = sources.classify(dict(template, FromType=ft, Organism=form), idx)
                    probes.append((form, ft, s["correct_name"], v.label, v.reason,
                                   _s(v.lpsn_id), _s(s["correct_lpsn_id"])))
    kept = [p for p in probes
            if not (p[3] == "non_type" and p[4] == schemas.HET_NAME_REASON and p[5] == p[6])]
    print(f"  probe: the rule removes {len(probes) - len(kept)} of {len(probes)} probe records filed under "
          f"{len(het_names)} heterotypic synonym names and {len(het_forms) - len(het_names)} autonym forms "
          f"of them, and the synonyms table gives {len(expected)} expected removals")
    for n, problem in left_out:
        print(f"    {n!r} is left out of the heterotypic synonym names the heterotypic_name_* checks test, "
              f"because {problem}")
    for form, ft, correct, label, reason, got_id, want_id in kept:
        print(f"    kept: a {ft!r} record filed under {form!r}, a heterotypic synonym of {correct!r} "
              f"(lpsn {want_id}), classified {label!r}, {reason!r}, lpsn {got_id or 'none'}")
    print(f"heterotypic-ENUM filter removed {len(removed_by_enum)} assemblies (disjoint set: "
          f"{len(set(removed_by_enum) & {a for a, _, _ in removed_by_name})} overlap)")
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
        print(f"    {n:<48} LPSN 16S = {sources.lpsn_16s(idx.in_scope[cid]) or '(none)'}")

    # ---------------------------------------------------------------- checks, on real data
    print("\n" + "=" * 78)
    print("invariants, on the real artefact:")
    fixpoint_hops = [{"lpsn_id": i, "hops": idx._fixpoint(i)[1]} for i in lib.stable_sorted(lpsn)]
    name_keyed = {r["full_name"]: r for r in lpsn.values()}
    autonym_pairs = [
        (
            lpsn[a]["full_name"],
            lpsn[p]["full_name"],
            bool(sources.type_strain_names(lpsn[a]) & sources.type_strain_names(lpsn[p])),
        )
        for p, a in lib.stable_sorted(idx.alias_parent_to_autonym.items())
    ]
    to_run = [
        ("heterotypic_name_removals_are_named", (removed_by_name, {(f, het_names[n]["correct_name"]) for f, n in het_forms.items()})),
        ("heterotypic_name_removed_set_is_the_ledger_set", ({acc for acc, _, _ in removed_by_name}, set(het_ledger))),
        ("heterotypic_name_ledger_rows_are_non_type", het_ledger),
        ("heterotypic_name_ledger_set_is_expected", (set(het_ledger), set(expected))),
        ("heterotypic_name_ledger_rows_carry_the_correct_name", (het_ledger, expected)),
        ("heterotypic_name_absent_from_type_genomes", type_hits),
        ("heterotypic_name_probes_exist", (len(het_names), template is not None, len(probes))),
        ("heterotypic_name_rule_removes_every_probe", kept),
        ("no_heterotypic_enum_in_type_set", type_rows),
        ("type_set_carries_only_type_enum", type_rows),
        ("resolver_exhibits_two_hops", fixpoint_hops),
        ("resolver_exhibits_self_pointer", fixpoint_hops),
        ("name_key_loses_codes", (len(lpsn), len(name_keyed))),
        ("ledger_labels_every_assembly", ({a["AssemblyAccession"] for a in asm}, set(genome_ledger["accession"]))),
        ("ledger_rows_carry_their_code", (genome_ledger.to_dict("records"),
                                          {_s(i): r["full_name"] for i, r in idx.in_scope.items()})),
        ("type_genomes_name_an_in_scope_code", ({int(r["lpsn_id"]) for r in type_rows}, set(idx.in_scope))),
        ("autonym_shares_parent_type", autonym_pairs),
    ]
    for name, data in to_run:
        lib.run_check(name, data)
        print(f"    PASS  {name}")
    print(f"    (resolver: {sum(1 for h in fixpoint_hops if h['hops'] >= 2)} records need >=2 hops, "
          f"{sum(1 for h in fixpoint_hops if h['hops'] == 0)} point at themselves)")
    print(f"    (name-keyed dict retains {len(name_keyed)} of {len(lpsn)} records; "
          f"{len(lpsn) - len(name_keyed)} codes would be lost)")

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
