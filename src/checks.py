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
import version


def _diff(a, b) -> str:
    a, b = set(a), set(b)
    return f"only in the first {lib.stable_sorted(a - b)[:5]}, only in the second {lib.stable_sorted(b - a)[:5]}"


# --------------------------------------------------------------------------------------
# 1. No type genome is filed under a name whose type strain is another one (a heterotypic
#    synonym of the correct name). sources.classify applies the rule, src/test_sources.py tests it.
# --------------------------------------------------------------------------------------


def type_genomes_share_the_type_strain(rows) -> None:
    """rows: (accession, the name NCBI files it under, LPSN's strain names of that name's type, those of the correct name's)."""
    bad = lib.stable_sorted((acc, name) for acc, name, filed, correct in rows if filed and correct and not filed & correct)
    lib.require(not bad, f"type genomes filed under a name with another type strain: {bad[:5]}")


lib.check(
    "type_genomes_share_the_type_strain",
    type_genomes_share_the_type_strain,
    known_fail_input=[("GCF_001932615.1", "Weissella jogaejeotgali", {"FOL01"}, {"DSM 15832"})],
    why="the genome of a synonym's type strain would stand for the correct name",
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
# 3. Every code is represented or explicitly abstains. Set equality, not a count:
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
# 4. The ledger labels every in-scope assembly. Nothing is silently dropped.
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
# 5. One identifier names exactly one sequence.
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
# 6. A merged artefact never carries a NaN where a name should be.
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
# 7. The autonym collapse merges one nomenclatural type, never two.
# --------------------------------------------------------------------------------------


def autonym_shares_parent_type(pairs) -> None:
    bad = lib.stable_sorted(
        (a, p) for a, p, shared in pairs if not shared
    )
    lib.require(not bad, f"autonym collapsed onto a parent with a different type: {bad[:5]}")


lib.check(
    "autonym_shares_parent_type",
    autonym_shares_parent_type,
    known_fail_input=[("Lactobacillus x subsp. x", "Lactobacillus x", False)],
    why="collapsing two distinct types into one record loses a species",
)


# --------------------------------------------------------------------------------------
# 8. Copies selected as representatives obey the declared policy.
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
    short = lib.stable_sorted(r["lpsn_id"] for r in rows if r["length"] < version.MIN_16S_LEN)
    lib.require(not short, f"representative copies below {version.MIN_16S_LEN} nt: {short[:5]}")
    lost = lib.stable_sorted(r["lpsn_id"] for r in rows if r["lost_stretch"] >= version.LOST_STRETCH)
    lib.require(not lost, f"genome copies that lack a stretch of the type strain's LPSN record: {lost[:5]}")


lib.check(
    "representatives_obey_copy_policy",
    representatives_obey_copy_policy,
    known_fail_input=[{"lpsn_id": 1, "source": "genome", "n_ambiguous": 3, "length": 1500, "lost_stretch": 0}],
    why="an N in a reference sequence silently degrades every downstream alignment",
)


# --------------------------------------------------------------------------------------
# The novelty-hunting fallback (src/fallback.py). Five properties, each with its own
# mechanism, and each fed the shape fallback.py passes.
# --------------------------------------------------------------------------------------


def abstentions_carry_a_reason(abst) -> None:
    """Every type strain without a sequence says why."""
    missing = [r.name for r in abst.itertuples(index=False) if not str(getattr(r, "reason", ""))]
    lib.require(not missing, f"abstentions carrying no reason: {missing[:5]}")


lib.check(
    "abstentions_carry_a_reason",
    abstentions_carry_a_reason,
    known_fail_input=pd.DataFrame([{"lpsn_id": "1", "name": "Aus bus", "status": "abstained", "reason": ""}]),
    why="a type strain left out without a word looks like one the build lost",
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
    unexplained = lib.stable_sorted(
        f"{name} {acc}" for name, acc, key, excl in resolved if acc and not key and not excl
    )
    lib.require(
        not unexplained,
        f"LPSN accessions that resolved to no bytes and are not recorded as rejected at "
        f"acquisition: {unexplained}. An accession that fails to resolve is a broken join until "
        f"shown otherwise, not a missing record.",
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
    16S is a sound sequence of another organism. Admitting it would give a variant of that
    organism the name of a species of the family. Absence of a measurement does not admit."""
    admitted = [c for c in cands if c.get("admitted")]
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


def fastani_read_every_genome(data) -> None:
    """data: (the genomes given to fastANI, those it compared with themselves)."""
    want, got = data
    lib.require_nonempty(want, "no type genome reached fastANI")
    lib.require(want == got, f"fastANI left out {lib.stable_sorted(want - got)[:3]}")


lib.check(
    "fastani_read_every_genome",
    fastani_read_every_genome,
    known_fail_input=({"GCF_000000001.1", "GCF_000000002.1"}, {"GCF_000000001.1"}),
    why="a genome fastANI could not read would look like one without a close relative",
)


def genomes_table_holds_every_assembly(data) -> None:
    """data: (the accessions of assemblies.csv, the accessions of genomes.csv)."""
    want, got = data
    lib.require_nonempty(want, "no assembly reached the genomes table")
    lib.require(lib.stable_sorted(want) == lib.stable_sorted(got), f"genomes.csv and assemblies.csv differ: {_diff(want, got)}")


lib.check(
    "genomes_table_holds_every_assembly",
    genomes_table_holds_every_assembly,
    known_fail_input=(["GCF_000000001.1", "GCF_000000002.1"], ["GCF_000000001.1"]),
    why="an assembly absent from the ANI report must stay in the table without a value, not leave it",
)


def genomes_table_carries_the_report(data) -> None:
    """data: (accession core -> values in genomes.csv, accession core -> the same values in NCBI's report)."""
    table, report = data
    lib.require_nonempty(report, "the ANI report is empty")
    bad = lib.stable_sorted(c for c, v in report.items() if table.get(c) != v)
    lib.require(not bad, f"{len(bad)} genomes whose ANI values are not those of NCBI's report: {bad[:3]}")


lib.check(
    "genomes_table_carries_the_report",
    genomes_table_carries_the_report,
    known_fail_input=({"000000001": ("98.1", "90.2", "species-match")}, {"000000001": ("89.1", "90.2", "mismatch")}),
    why="a value joined to the wrong assembly would place a genome in the wrong species",
)


def type_strains_table_holds_every_code(data) -> None:
    """data: (the lpsn_ids of codes.csv, the lpsn_ids with a 16S record, the rows of type_strains.csv)."""
    codes, with_seq, rows = data
    lib.require_nonempty(rows, "no type strain reached the table")
    got = [r["lpsn_id"] for r in rows]
    lib.require(lib.stable_sorted(codes) == lib.stable_sorted(got), f"type_strains.csv and codes.csv differ: {_diff(codes, got)}")
    bad = [r["name"] for r in rows if (r["has_16s"] == "yes") != (r["lpsn_id"] in with_seq)
           or (r["has_16s"] == "yes") != bool(r["accession_16s"]) or (r["has_16s"] == "no") != bool(r["missing_16s_reason"])]
    lib.require(not bad, f"type strains whose 16S columns contradict each other: {bad[:5]}")


lib.check(
    "type_strains_table_holds_every_code",
    type_strains_table_holds_every_code,
    known_fail_input=(["1"], set(), [{"lpsn_id": "1", "name": "Aus bus", "has_16s": "no", "accession_16s": "",
                                      "missing_16s_reason": ""}]),
    why="a type strain without a 16S record must say why",
)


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
