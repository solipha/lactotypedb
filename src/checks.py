#!/usr/bin/env python3
"""The invariants of the build, each registered only after being watched to go to FAIL.

`lib.check()` runs every check against its known-FAIL input at import time and refuses to
register one that does not fire. Importing this module is therefore itself the proof that
no check here is vacuous.

    bash src/run.sh checks --fail     # print every check going to FAIL on the input it catches

Each known-FAIL input below is the defect itself, taken upstream of the step that repairs it, so
every check has a failing row to fire on.
"""

from __future__ import annotations

import sys

import pandas as pd

import lib
import schemas

# --------------------------------------------------------------------------------------
# 1. The heterotypic-synonym-name rule of sources.classify, in eight checks, one condition each.
#    The removal record of each removed assembly carries a heterotypic synonym name and its correct
#    name. The removed set equals the ledger rows that carry the rule's reason, those rows are
#    labelled non_type, the set equals the removals derived from the synonyms table, and each row
#    carries the correct name derived there. No row of type_genomes is filed under one of the
#    heterotypic synonym names build.py derives from the synonyms table and the LPSN index, or under
#    the autonym trinomial of one that LPSN holds no record of. Probe
#    records exist, and the rule removes each one. On a snapshot with no type-material assembly
#    filed under such a name, the probes are the only test that the rule removes one. A build that
#    makes no probe record stops.
# --------------------------------------------------------------------------------------


def _diff(a, b) -> str:
    a, b = set(a), set(b)
    return f"only in the first {lib.stable_sorted(a - b)[:5]}, only in the second {lib.stable_sorted(b - a)[:5]}"


def heterotypic_name_removals_are_named(data) -> None:
    removed, het_pairs = data
    for acc, filed_under, correct in removed:
        lib.require(
            (filed_under, correct) in het_pairs,
            f"{acc} was removed as filed under {filed_under!r} with the correct name {correct!r}, and build.py "
            f"derives no such pair of heterotypic synonym name and correct name",
        )


lib.check(
    "heterotypic_name_removals_are_named",
    heterotypic_name_removals_are_named,
    known_fail_input=([("GCF_001932615.1", "Weissella jogaejeotgali", "Weissella jogaejeotgali")],
                      {("Weissella jogaejeotgali", "Weissella thailandensis")}),
    why="a removal record that names the wrong pair of names",
)


def heterotypic_name_removed_set_is_the_ledger_set(data) -> None:
    removed, ledger = data
    lib.require(
        set(removed) == set(ledger),
        f"build.py recorded {len(set(removed))} removals, and the ledger gives "
        f"{schemas.HET_NAME_REASON!r} to {len(set(ledger))}. Removed against ledger, {_diff(removed, ledger)}",
    )


lib.check(
    "heterotypic_name_removed_set_is_the_ledger_set",
    heterotypic_name_removed_set_is_the_ledger_set,
    known_fail_input=(set(), {"GCF_001932615.1"}),
    why="build.py's removed set and the ledger rows that carry the rule's reason disagree",
)


def heterotypic_name_ledger_rows_are_non_type(ledger) -> None:
    wrong = lib.stable_sorted(acc for acc, (label, _, _) in ledger.items() if label != "non_type")
    lib.require(not wrong, f"ledger rows with the reason {schemas.HET_NAME_REASON!r} but a label other "
                           f"than non_type, e.g. {wrong[:5]}")


lib.check(
    "heterotypic_name_ledger_rows_are_non_type",
    heterotypic_name_ledger_rows_are_non_type,
    known_fail_input={"GCF_001932615.1": ("type", "783099", "Weissella thailandensis")},
    why="a ledger row that gives the rule's reason with another label",
)


def heterotypic_name_ledger_set_is_expected(data) -> None:
    ledger, expected = data
    lib.require(
        set(ledger) == set(expected),
        f"the ledger gives {schemas.HET_NAME_REASON!r} to {len(set(ledger))} assemblies, and the synonyms "
        f"table gives {len(set(expected))} expected removals. Ledger against expected, {_diff(ledger, expected)}",
    )


lib.check(
    "heterotypic_name_ledger_set_is_expected",
    heterotypic_name_ledger_set_is_expected,
    known_fail_input=(set(), {"GCF_001932615.1"}),
    why="an assembly filed under a heterotypic synonym name that the build keeps",
)


def heterotypic_name_ledger_rows_carry_the_correct_name(data) -> None:
    ledger, expected = data
    wrong = lib.stable_sorted(
        acc for acc in set(ledger) & set(expected) if ledger[acc][1:] != expected[acc][1:]
    )
    lib.require(not wrong, f"ledger rows whose lpsn_id and name differ from the correct name the synonyms "
                           f"table gives, e.g. {[(a, ledger[a][1:], expected[a][1:]) for a in wrong[:3]]}")


lib.check(
    "heterotypic_name_ledger_rows_carry_the_correct_name",
    heterotypic_name_ledger_rows_carry_the_correct_name,
    known_fail_input=({"GCF_001932615.1": ("non_type", "", "")},
                      {"GCF_001932615.1": ("Weissella jogaejeotgali", "783099", "Weissella thailandensis")}),
    why="a ledger row that names another correct name, or none",
)


def heterotypic_name_absent_from_type_genomes(type_hits) -> None:
    lib.require(
        not type_hits,
        f"type_genomes holds {len(type_hits)} assemblies filed under a heterotypic synonym name, "
        f"e.g. {list(type_hits)[:5]}",
    )


lib.check(
    "heterotypic_name_absent_from_type_genomes",
    heterotypic_name_absent_from_type_genomes,
    known_fail_input=[("GCF_001932615.1", "Weissella jogaejeotgali")],
    why="a type genome filed under a heterotypic synonym name",
)


def heterotypic_name_probes_exist(data) -> None:
    n_names, has_template, n_probes = data
    lib.require(
        n_probes > 0,
        f"no probe record was built. build.py derives {n_names} heterotypic synonym names from the synonyms "
        f"table and the LPSN index, and the snapshot holds {'a' if has_template else 'no'} type-material "
        f"record to copy",
    )


lib.check(
    "heterotypic_name_probes_exist",
    heterotypic_name_probes_exist,
    known_fail_input=(27, False, 0),
    why="a snapshot with no probe record leaves the rule untested",
)


def heterotypic_name_rule_removes_every_probe(kept) -> None:
    lib.require(not kept, f"sources.classify keeps {len(kept)} probe records filed under a heterotypic "
                          f"synonym name, e.g. {list(kept)[:3]}")


lib.check(
    "heterotypic_name_rule_removes_every_probe",
    heterotypic_name_rule_removes_every_probe,
    known_fail_input=[("Weissella jogaejeotgali", "assembly from type material", "Weissella thailandensis",
                       "type", "type material for its own name", "783099", "783099")],
    why="a rule that keeps type material filed under a heterotypic synonym name",
)


# --------------------------------------------------------------------------------------
# 2. Zero assemblies bearing the heterotypic enum survive into the type set.
#    A different mechanism from (1), and disjoint from it in this snapshot.
# --------------------------------------------------------------------------------------

_HET_ENUM = "assembly from heterotypic synonym type material"


def no_heterotypic_enum_in_type_set(type_rows) -> None:
    bad = lib.stable_sorted(r["accession"] for r in type_rows if r["from_type_raw"] == _HET_ENUM)
    lib.require(not bad, f"heterotypic-synonym type material entered the type set: {bad}")


lib.check(
    "no_heterotypic_enum_in_type_set",
    no_heterotypic_enum_in_type_set,
    known_fail_input=[{"accession": "GCF_000179875.1", "from_type_raw": _HET_ENUM}],
    why="reading PropertyList's 'from-type' token as a boolean admits exactly these",
)


def type_set_carries_only_type_enum(type_rows) -> None:
    allowed = {"assembly from type material", "assembly designated as neotype"}
    bad = lib.stable_sorted(
        (r["accession"], r["from_type_raw"]) for r in type_rows if r["from_type_raw"] not in allowed
    )
    lib.require(not bad, f"type set contains rows whose enum is not a type value: {bad[:5]}")


lib.check(
    "type_set_carries_only_type_enum",
    type_set_carries_only_type_enum,
    known_fail_input=[{"accession": "GCF_051903945.1", "from_type_raw": "not used as type"}],
    why="'not used as type' also carries the 'from-type' PropertyList token",
)


# --------------------------------------------------------------------------------------
# 3. The transitive resolver exhibits a record needing two hops, and one pointing at
#    itself. A one-hop resolver silently keeps a superseded name.
# --------------------------------------------------------------------------------------


def resolver_exhibits_two_hops(resolutions) -> None:
    multi = [r for r in resolutions if r["hops"] >= 2]
    lib.require_nonempty(
        multi, "no record needed two hops to reach its correct name; the resolver is untested"
    )


lib.check(
    "resolver_exhibits_two_hops",
    resolver_exhibits_two_hops,
    known_fail_input=[{"lpsn_id": 1, "hops": 0}, {"lpsn_id": 2, "hops": 1}],
    why="a single-hop resolver passes every one-hop record and quietly fails the chains",
)


def resolver_exhibits_self_pointer(resolutions) -> None:
    selfp = [r for r in resolutions if r["hops"] == 0]
    lib.require_nonempty(selfp, "no record points at itself; the fixpoint branch never ran")


lib.check(
    "resolver_exhibits_self_pointer",
    resolver_exhibits_self_pointer,
    known_fail_input=[{"lpsn_id": 1, "hops": 1}],
    why="a resolver that never terminates on a self-pointer loops or drops the correct names",
)


# --------------------------------------------------------------------------------------
# 4. A name-keyed dict loses codes that an id-keyed dict retains.
#    A species name is not a key, not even inside LPSN.
# --------------------------------------------------------------------------------------


def name_key_loses_codes(counts) -> None:
    n_by_id, n_by_name = counts
    lib.require(
        n_by_name < n_by_id,
        f"a name-keyed dict retained every record ({n_by_name} of {n_by_id}). Either LPSN "
        f"carries no name under two ids, or the demonstration is not reading LPSN",
    )


lib.check(
    "name_key_loses_codes",
    name_key_loses_codes,
    known_fail_input=(843, 843),
    why="proves, on real data, that keying on the name would silently drop records",
)


# --------------------------------------------------------------------------------------
# 5. Every code is represented or explicitly abstains. Set equality, not a count:
#    deleting one correct row and adding one wrong row leaves the count unchanged.
# --------------------------------------------------------------------------------------


def every_code_represented_or_abstains(state) -> None:
    codes, represented, abstained = state
    overlap = represented & abstained
    lib.require(not overlap, f"codes both represented and abstaining: {lib.stable_sorted(overlap)[:5]}")
    missing = codes - (represented | abstained)
    extra = (represented | abstained) - codes
    lib.require(
        not missing and not extra,
        f"representation is not a partition of the codes. "
        f"unaccounted={lib.stable_sorted(missing)[:5]} not-a-code={lib.stable_sorted(extra)[:5]}",
    )


lib.check(
    "every_code_represented_or_abstains",
    every_code_represented_or_abstains,
    known_fail_input=({1, 2, 3}, {1, 2}, set()),
    why="a count would report 2 of 3 and pass a suite that only checks n>0",
)


# --------------------------------------------------------------------------------------
# 6. The ledger labels every in-scope assembly. Nothing is silently dropped.
# --------------------------------------------------------------------------------------


def ledger_labels_every_assembly(state) -> None:
    all_acc, labelled = state
    missing = all_acc - labelled
    extra = labelled - all_acc
    lib.require(
        not missing and not extra,
        f"the ledger is not a partition of the assemblies. "
        f"unlabelled={lib.stable_sorted(missing)[:5]} invented={lib.stable_sorted(extra)[:5]}",
    )


lib.check(
    "ledger_labels_every_assembly",
    ledger_labels_every_assembly,
    known_fail_input=({"GCF_1.1", "GCF_2.1"}, {"GCF_1.1"}),
    why="a filter that drops rows instead of labelling them looks like a clean run",
)


# A type or non_type row carries the in-scope LPSN record its name resolved to, and the name of
# that record. An unassigned row carries neither. `in_scope` maps each in-scope id, as text, to its
# full name.
def ledger_rows_carry_their_code(data) -> None:
    rows, in_scope = data
    wrong = []
    for r in rows:
        lid, named = r["lpsn_id"], r["label"] in ("type", "non_type")
        if named != (lid != "") or (lid and in_scope.get(lid) != r["name"]) or (not lid and r["name"]):
            wrong.append((r["accession"], r["label"], lid, r["name"]))
    lib.require(not wrong, f"{len(wrong)} genome_ledger rows whose lpsn_id or name disagrees with the label "
                           f"or with the LPSN record, e.g. {wrong[:3]}")


lib.check(
    "ledger_rows_carry_their_code",
    ledger_rows_carry_their_code,
    known_fail_input=([{"accession": "GCA_000149065.2", "label": "non_type", "lpsn_id": "",
                        "name": "Lactobacillus iners", "reason": "not type material"}],
                      {"777324": "Lactobacillus iners"}),
    why="a ledger whose non-type rows lost their LPSN id",
)


# --------------------------------------------------------------------------------------
# 7. One identifier names exactly one sequence. Run once with `extraction_method` dropped
#    from the key and watch it fail.
# --------------------------------------------------------------------------------------


def one_identifier_one_sequence(rows) -> None:
    ids = [r["key"] for r in rows]
    pairs = {(r["key"], r["sha256"]) for r in rows}
    lib.require(
        len(set(ids)) == len(pairs),
        f"{len(pairs) - len(set(ids))} identifier(s) name more than one sequence. "
        f"len(set(ids))={len(set(ids))} len(set((id,sha)))={len(pairs)}",
    )


lib.check(
    "one_identifier_one_sequence",
    one_identifier_one_sequence,
    known_fail_input=[
        {"key": ("GCF_1.1", "contig1:100-1600"), "sha256": "aaa"},
        {"key": ("GCF_1.1", "contig1:100-1600"), "sha256": "bbb"},
    ],
    why="this is the pair that collides when extraction_method is dropped from the key",
)


# --------------------------------------------------------------------------------------
# 8. A merged artefact never carries a NaN where a name should be.
# --------------------------------------------------------------------------------------


def type_genomes_name_an_in_scope_code(state) -> None:
    type_ids, code_ids = state
    orphan = type_ids - code_ids
    lib.require(not orphan, f"type genomes attributed to non-codes: {lib.stable_sorted(orphan)[:5]}")


lib.check(
    "type_genomes_name_an_in_scope_code",
    type_genomes_name_an_in_scope_code,
    known_fail_input=({14602, 10708}, {10708}),
    why="14602 is Lacticaseibacillus zeae, validly published but out of scope",
)


# --------------------------------------------------------------------------------------
# 9. The autonym collapse merges one nomenclatural type, never two.
# --------------------------------------------------------------------------------------


def autonym_shares_parent_type(pairs) -> None:
    bad = lib.stable_sorted(
        (a, p) for a, p, shared in pairs if not shared
    )
    lib.require(not bad, f"autonym collapsed onto a parent with a different type: {bad[:5]}")
    lib.require_nonempty(pairs, "no autonym was examined; the collapse never ran")


lib.check(
    "autonym_shares_parent_type",
    autonym_shares_parent_type,
    known_fail_input=[("Lactobacillus x subsp. x", "Lactobacillus x", False)],
    why="collapsing two distinct types into one record loses a species",
)


# --------------------------------------------------------------------------------------
# 10. Copies selected as representatives obey the declared policy.
# --------------------------------------------------------------------------------------


def representatives_obey_copy_policy(rows) -> None:
    """Length is a property of the sequence and applies to every source.

    Zero ambiguity is required only of a genome-derived copy: an assembly consensus that
    is ambiguous at a 16S position is an assembly defect. An LPSN-published record is a
    Sanger read of the type strain, IUPAC codes and all, and there is no alternative
    source for it, so its ambiguity is counted and shipped rather than used to drop it.
    """
    bad_amb = lib.stable_sorted(r["lpsn_id"] for r in rows if r["source"] == "genome" and r["n_ambiguous"] > 0)
    lib.require(not bad_amb, f"genome-derived representatives carrying ambiguous bases: {bad_amb[:5]}")
    short = lib.stable_sorted(r["lpsn_id"] for r in rows if r["length"] < MIN_16S_LEN)
    lib.require(not short, f"representative copies below {MIN_16S_LEN} nt: {short[:5]}")


MIN_16S_LEN = 1400
LONGEST_COPY_FRACTION = 0.99

lib.check(
    "representatives_obey_copy_policy",
    representatives_obey_copy_policy,
    known_fail_input=[{"lpsn_id": 1, "source": "genome", "n_ambiguous": 3, "length": 1500}],
    why="an N in a reference sequence silently degrades every downstream alignment",
)


# --------------------------------------------------------------------------------------
# The novelty-hunting fallback (src/fallback.py). Five properties, each with its own
# mechanism, and each fed the shape fallback.py really passes, not a convenient stub
# (a guard that has never seen the caller's real input is documentation).
# --------------------------------------------------------------------------------------


def fallback_has_abstentions_to_serve(abst) -> None:
    """The fallback exists to serve the abstaining codes. An empty abstained set means either
    the reference now covers every code, or the status filter is reading the wrong column;
    those are opposite situations and must not share a silent zero."""
    lib.require(
        len(abst) > 0,
        "no rows with status=abstained in database_ledger.csv. Either nothing abstains (in "
        "which case the fallback has no work and should say so, not write an empty artefact) "
        "or the status filter no longer matches the column's values.",
    )
    missing = [r.name for r in abst.itertuples(index=False) if not str(getattr(r, "reason", ""))]
    lib.require(not missing, f"abstentions carrying no reason: {missing[:5]}")


lib.check(
    "fallback_has_abstentions_to_serve",
    fallback_has_abstentions_to_serve,
    known_fail_input=pd.DataFrame(columns=["lpsn_id", "name", "status", "reason"]),
    why="an empty abstained set is indistinguishable from a filter reading the wrong column",
)


def fallback_lpsn_accessions_resolve(resolved) -> None:
    """Every LPSN 16S accession an abstaining code carries must either resolve to bytes in the
    frozen snapshot, or be recorded in the acquisition manifest as fetched-and-rejected. Nothing
    may be unresolved for no stated reason.

    This is the check that catches the join, not the data. LPSN publishes 'LC495593' and the
    snapshot is keyed 'LC495593.1', so a lookup that does not strip the version misses every row
    and writes "not in the snapshot" into a reason column, where it reads as a property of the
    source rather than as a broken join. Rows: (name, accession, resolved_key,
    excluded_at_acquisition), the shape fallback.lpsn_candidates builds."""
    lib.require_nonempty(resolved, "no abstaining code was examined for an LPSN 16S accession")
    with_acc = [r for r in resolved if r[1]]
    lib.require(
        bool(with_acc),
        "not one abstaining code carries an LPSN 16S accession. Either LPSN publishes none for "
        "any of them, or the accession column is being read from the wrong place.",
    )
    unexplained = lib.stable_sorted(
        f"{name} {acc}" for name, acc, key, excl in resolved if acc and not key and not excl
    )
    lib.require(
        not unexplained,
        f"LPSN accessions that resolved to no bytes and are not recorded as rejected at "
        f"acquisition: {unexplained}. An accession that fails to resolve is a broken join until "
        f"shown otherwise, not a missing record.",
    )
    n_res = sum(1 for _n, a, k, _e in resolved if a and k)
    lib.require(
        n_res > 0,
        f"{len(with_acc)} abstaining codes carry an LPSN 16S accession and not one resolved to "
        f"bytes. A join returning zero on real data is a claim about a key space; prove it.",
    )


lib.check(
    "fallback_lpsn_accessions_resolve",
    fallback_lpsn_accessions_resolve,
    known_fail_input=[("Lactobacillus nasalidis", "LC495593", "", False),
                      ("Weissella uvarum", "KF999666", "", False)],
    why="the unversioned/versioned accession mismatch makes every lookup miss, and the miss is "
        "written into a reason column where it reads as a fact about LPSN",
)


def fallback_fragment_bytes_match_operons_hash(verified) -> None:
    """Every genome fragment is re-sliced from the staged genome; the bytes the coordinates
    name must hash to what operons.csv recorded, and their length must match the recorded
    length. The bytes are re-hashed rather than trusted from the recorded column."""
    lib.require_nonempty(verified, "no genome fragment was re-sliced for the fallback pool")
    bad = lib.stable_sorted(
        f"{key} recomputed {got[:12]} != recorded {want[:12]}"
        for key, got, want, _n, _m in verified if got != want
    )
    lib.require(not bad, f"fallback fragment bytes do not match operons.csv: {bad[:5]}")
    wrong = lib.stable_sorted(f"{key} sliced {n} nt != recorded {m}"
                              for key, _g, _w, n, m in verified if n != m)
    lib.require(not wrong, f"fallback fragment lengths disagree with operons.csv: {wrong[:5]}")


lib.check(
    "fallback_fragment_bytes_match_operons_hash",
    fallback_fragment_bytes_match_operons_hash,
    known_fail_input=[("GCF_000000000.1:CONTIG#1", "a" * 64, "b" * 64, 500, 500)],
    why="a coordinate that has drifted from its recorded bytes joins to nothing and errors "
        "nowhere; the fallback would then publish some other locus under this species' name",
)


_COHERENT = "pass"


def fallback_excludes_out_of_family(cands) -> None:
    """No candidate admitted to the pool may have failed, or be unmeasured against, the
    family-coherence screen. One abstention is a name reclassified out of the family, and its
    16S is a sound sequence of the wrong organism. Admitting it would make a
    read of that organism read as a known Lactobacillaceae, which returns a species call for a
    than the gap the fallback closes. Absence of a measurement does not admit."""
    admitted = [c for c in cands if c.get("admitted")]
    lib.require_nonempty(admitted, "the fallback pool admitted nothing")
    bad = lib.stable_sorted(
        f"{c['name']} {c.get('accession') or c.get('locus')} coherence={c.get('coherence')!r} "
        f"id={c.get('family_best_id')!r}"
        for c in admitted if c.get("coherence") != _COHERENT
    )
    lib.require(not bad, f"candidates admitted without a passing family-coherence measurement: {bad}")


lib.check(
    "fallback_excludes_out_of_family",
    fallback_excludes_out_of_family,
    known_fail_input=[{"name": "Lactobacillus rogosae", "accession": "GU269544.1", "locus": "",
                       "source": "lpsn_partial", "coherence": "fail", "family_best_id": "80.3",
                       "admitted": True}],
    why="the one abstention that is not a Lactobacillaceae 16S is exactly the one a name-blind "
        "pool would admit, because its sequence is a perfectly good 16S",
)


def fallback_never_in_reference(sets) -> None:
    """The fallback is a second-pass screen, never part of the reference. The two sequence sets
    must be disjoint. Both sides are sha256 of sequence bytes, so this compares one key space
    to itself, not two namespaces whose intersection is empty by construction."""
    ref, pool = sets
    lib.require_nonempty(ref, "the reference FASTA read as empty")
    lib.require_nonempty(pool, "the fallback pool read as empty")
    both = lib.stable_sorted(ref & pool)
    lib.require(
        not both,
        f"{len(both)} sequence(s) are in both the reference and the fallback pool "
        f"(|ref|={len(ref)}, |pool|={len(pool)}): {[h[:12] for h in both[:5]]}. The pool holds "
        f"sequences that failed the reference's admission gates; a member of both means one of "
        f"the two is wrong about what it is.",
    )


lib.check(
    "fallback_never_in_reference",
    fallback_never_in_reference,
    known_fail_input=({"a" * 64, "b" * 64}, {"b" * 64, "c" * 64}),
    why="merging the fallback into the reference is the one use that would change what the "
        "reference is, and it is a two-line mistake to make",
)


def fallback_insert_within_reference_window(rows) -> None:
    """Every insert marked admitted lies inside the reference window recorded on its own row,
    and every insert outside it is marked not admitted. Checked in both directions, on the
    deposited rows, so the property is observable from the artefact."""
    lib.require_nonempty(rows, "no region rows were built for the fallback")
    bad_in = lib.stable_sorted(
        f"{r['region']} {r['name']}: {r['insert_len']} outside {r['ref_min']}-{r['ref_max']}"
        for r in rows if r["admitted"] == "true"
        and not (int(r["ref_min"]) <= int(r["insert_len"]) <= int(r["ref_max"]))
    )
    lib.require(not bad_in, f"admitted inserts outside the reference window: {bad_in[:5]}")
    bad_out = lib.stable_sorted(
        f"{r['region']} {r['name']}: {r['insert_len']} inside {r['ref_min']}-{r['ref_max']}"
        for r in rows if r["admitted"] == "false" and r["insert_len"] != ""
        and int(r["ref_min"]) <= int(r["insert_len"]) <= int(r["ref_max"])
    )
    lib.require(not bad_out, f"rejected inserts that are inside the window: {bad_out[:5]}")


lib.check(
    "fallback_insert_within_reference_window",
    fallback_insert_within_reference_window,
    known_fail_input=[{"region": "V4", "name": "X y", "insert_len": "101", "ref_min": "252",
                       "ref_max": "256", "admitted": "true"}],
    why="a truncated insert is short, so it matches promiscuously; admitting one turns the "
        "fallback from a check on a novelty call into a manufacturer of false non-novelty",
)


# --------------------------------------------------------------------------------------


def main(argv: list[str]) -> int:
    lib.provenance(lib)
    if "--fail" in argv:
        n = lib.demonstrate_fail()
        print(f"\n{n} checks, {n} observed going to FAIL. None is registered without a known-FAIL input.")
        return 0
    print("checks.py: import-time registration already proved every check can go to FAIL.")
    print(f"{len(lib.registered_checks())} registered. Run with --fail to see each one fire.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
