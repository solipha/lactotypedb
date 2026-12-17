#!/usr/bin/env python3
"""LPSN and NCBI raw records, and the single rule that joins them.

    A genome is a type-strain genome for a name if, and only if, NCBI's
    relation_to_type_material field says 'assembly from type material' or 'assembly
    designated as neotype', and the organism name NCBI filed it under is not a
    heterotypic synonym of that name.

No strain string is ever parsed. No culture-collection number is ever matched against
NCBI. Homotypic versus heterotypic is decided by intersecting `type_strain_names` between
two LPSN records, and by nothing else.

Everything here reads raw records.
"""

from __future__ import annotations

import collections
import csv
import json
import re
from dataclasses import dataclass
from typing import Any

import lib
import schemas

FAMILY_LPSN_ID = 728  # Lactobacillaceae

# ---- threshold values (hardcoded per the literature, never re-derived) ----------------
# Genome admission gate: two independent gates on the CheckM v1 completeness and contamination
# NCBI reports (the tool is Parks 2015; the values are read from NCBI Datasets and are not
# recomputed here). The identifiers below are historical and the deposited column keeps the name,
# because renaming it would move every checksum in RUN.json. These are not the MIMAG bounds.
# MIMAG (Bowers 2017) sets a strict >90% / <5% high-quality draft, scoped to metagenome-assembled
# and single-amplified genomes rather than isolate assemblies, and additionally requires the 23S,
# 16S and 5S rRNA genes and tRNAs for at least 18 amino acids, none of which this build checks.
# The bounds applied here are inclusive on both sides, so a genome on either boundary is admitted.
# GCF_965136155.1 (Levilactobacillus brevis) sits at exactly 5.00% contamination, is admitted here,
# and would fail MIMAG. The value is not cited to a standard. It is what the build does, and
# CITATIONS.md says so in the same terms.
MIMAG_MIN_COMPLETENESS = 90.0   # per cent, inclusive
MIMAG_MAX_CONTAMINATION = 5.0   # per cent, inclusive
# A deposited (non-genome-extracted) 16S record tolerates up to this fraction of IUPAC ambiguity;
# a genome-extracted copy must have none. The value follows the Living Tree Project's own sequence
# inclusion criterion as Yarza 2014 states it, an average proportion of ambiguous positions below
# 1%. LTP's bound is strict and this one is inclusive, so a record at exactly 1% is admitted here
# and would be excluded there.
MAX_DEPOSITED_IUPAC_FRACTION = 0.01


def passes_mimag(completeness, contamination) -> str:
    """The admission verdict as 'true' | 'false' | 'unknown'.

    A genome is 'false' if a *present* CheckM value confirms it below the standard on either
    gate. A completeness of 80 % fails the >= 90 % gate whatever the contamination is, so a
    missing contamination cannot rescue it. It is 'true' only if both present values pass. Any
    other case (a value missing, and no present value failing) is 'unknown': no present value
    confirms the genome as high-quality, and none fails it. It is neither confirmed nor condemned.
    """
    c = None if completeness in ("", None) else float(completeness)
    x = None if contamination in ("", None) else float(contamination)
    if (c is not None and c < MIMAG_MIN_COMPLETENESS) or (x is not None and x > MIMAG_MAX_CONTAMINATION):
        return "false"
    if c is not None and x is not None:  # both present and, from above, both pass
        return "true"
    return "unknown"


def genome_admitted(passes: str) -> bool:
    """A genome may contribute a 16S copy unless CheckM confirms it fails the MIMAG gate.

    'false' (a real value below the standard) is rejected, and its code falls back down the
    ladder. 'unknown' (no CheckM value) is not condemned on absent evidence; it is admitted
    but ranked worst (see rank_type_genome), so any confirmed-good genome replaces it and it
    is used only as the sole option.
    """
    return passes != "false"

# --------------------------------------------------------------------------------------
# LPSN
# --------------------------------------------------------------------------------------


def load_lpsn(path: str) -> dict[int, dict]:
    raw = json.load(open(path))
    recs: dict[int, dict] = {}
    for k, v in raw.items():
        if int(k) != v["id"]:
            raise lib.LactoError(f"lpsn_raw.json: key {k} != record id {v['id']}")
        recs[v["id"]] = v
    return recs


def status_kind(rec: dict) -> str:
    """The taxonomic status, as a closed six-valued enum. Never a boolean.

    'synonym of its species (division into subspecies abandoned)' -> 'synonym of its species'
    A record carrying that status points at *itself* as its correct name. Reading the
    presence of 'synonym' in the string, or reading the self-pointer as "is a correct
    name", each promotes a dead autonym to a species.
    """
    return lib.enum_value(
        rec["lpsn_taxonomic_status"].split(" (")[0], schemas.LPSN_STATUS_KIND, "lpsn_taxonomic_status"
    )


def is_validly_published(rec: dict) -> bool:
    return lib.enum_value(
        rec["nomenclatural_status"], schemas.LPSN_NOMENCLATURAL_STATUS, "nomenclatural_status"
    )


def is_autonym(rec: dict) -> bool:
    """Structural. `Lacticaseibacillus` contains `casei`; never test with a substring."""
    return (
        rec["category"] == "subspecies"
        and rec.get("species_epithet") is not None
        and rec.get("species_epithet") == rec.get("subspecies_epithet")
    )


def type_strain_names(rec: dict) -> set[str]:
    return set(rec.get("type_strain_names") or [])


def lpsn_16s(rec: dict) -> str:
    """The 16S accession LPSN publishes, from `molecules`.

    Genus and family records have no `molecules`.
    """
    mols = rec.get("molecules") or []
    hits = [m["identifier"] for m in mols if m.get("kind") == "16S rRNA gene"]
    if len(hits) > 1:
        raise lib.LactoError(f"{rec['full_name']}: {len(hits)} 16S molecules, expected at most 1")
    return hits[0] if hits else ""


@dataclass
class Resolution:
    """Where a name ends up, and how it got there."""

    terminal_id: int
    in_snapshot: bool
    hops: int
    folded_autonyms: tuple[int, ...] = ()


class LpsnIndex:
    def __init__(self, recs: dict[int, dict]) -> None:
        self.recs = recs
        self.name2ids: dict[str, set[int]] = collections.defaultdict(set)
        for r in recs.values():
            self.name2ids[r["full_name"]].add(r["id"])

        # A live autonym and its parent species share one nomenclatural type. Collapse
        # them: one record per type, filed under the autonym, parent as a queryable alias.
        self.alias_parent_to_autonym: dict[int, int] = {}
        for r in recs.values():
            if is_autonym(r) and status_kind(r) == "correct name":
                p = recs[r["lpsn_parent_id"]]
                if status_kind(p) != "correct name":
                    raise lib.LactoError(
                        f"live autonym {r['full_name']!r} has a parent that is not a correct "
                        f"name ({p['full_name']!r}, {status_kind(p)!r})"
                    )
                if not (type_strain_names(r) & type_strain_names(p)):
                    raise lib.LactoError(
                        f"autonym {r['full_name']!r} shares no type strain name with its parent "
                        f"{p['full_name']!r}; the collapse would merge two nomenclatural types"
                    )
                self.alias_parent_to_autonym[p["id"]] = r["id"]

        self.in_scope: dict[int, dict] = {
            r["id"]: r
            for r in recs.values()
            if r["category"] in ("species", "subspecies")
            and is_validly_published(r)
            and status_kind(r) in schemas.IN_SCOPE_STATUS_KIND
            and r["id"] not in self.alias_parent_to_autonym
        }

    def lpsn_16s(self, cid: int) -> str:
        """The 16S accession LPSN names for a type strain. For a type subspecies it can stand on the page of the
        species alone, whose type strain is the same."""
        rec = self.recs[cid]
        return lpsn_16s(rec) or (lpsn_16s(self.recs[rec["lpsn_parent_id"]]) if is_autonym(rec) else "")

    # -- resolution ---------------------------------------------------------------------

    def _fixpoint(self, i: int) -> tuple[int, int]:
        """Follow lpsn_correct_name_id to a fixpoint. A missing pointer means 'self'."""
        seen: list[int] = []
        hops = 0
        while True:
            r = self.recs.get(i)
            if r is None:
                return i, hops  # left the family snapshot
            nxt = r.get("lpsn_correct_name_id")
            if nxt is None or nxt == i:
                return i, hops
            if nxt in seen:
                raise lib.LactoError(f"correct-name cycle through {seen + [nxt]}")
            seen.append(i)
            i, hops = nxt, hops + 1

    def resolve(self, i: int) -> Resolution:
        """Resolve an LPSN id to the record that carries its nomenclatural type.

        A *dead* autonym (division abandoned, or orphaned) is not an independent name: it
        denotes its parent species' type, and resolves through it. A *live* autonym is a
        correct name and terminates here.
        """
        folded: list[int] = []
        total = 0
        cur = i
        for _ in range(len(self.recs) + 1):
            t, hops = self._fixpoint(cur)
            total += hops
            r = self.recs.get(t)
            if r is None:
                return Resolution(t, False, total, tuple(folded))
            if is_autonym(r) and status_kind(r) != "correct name":
                folded.append(t)
                cur = r["lpsn_parent_id"]
                continue
            return Resolution(t, True, total, tuple(folded))
        raise lib.LactoError(f"resolution did not terminate from {i}")

    def canonical(self, i: int) -> int:
        """Map an in-scope parent species onto the live autonym that absorbed it."""
        return self.alias_parent_to_autonym.get(i, i)

    # -- name lookup --------------------------------------------------------------------

    def lookup_name(self, name: str) -> tuple[frozenset[int], int | None, str]:
        """Exact table lookup, then a structural autonym fold. Never a prefix or substring.

        Returns (source LPSN ids for the name, the in-scope record id or None, how).
        """
        ids = self.name2ids.get(name)
        how = "exact"
        if not ids:
            folded = fold_autonym(name)
            if folded and folded in self.name2ids:
                ids, how = self.name2ids[folded], "autonym_fold"
            else:
                return frozenset(), None, "absent"

        terminals = {self.resolve(i).terminal_id for i in ids}
        if len(terminals) != 1:
            raise lib.LactoError(
                f"name {name!r} carries ids {sorted(ids)} resolving to {sorted(terminals)}; "
                f"one identifier must resolve to exactly one object"
            )
        t = terminals.pop()
        if t not in self.recs:
            return frozenset(ids), None, "out_of_family"
        c = self.canonical(t)
        return frozenset(ids), (c if c in self.in_scope else None), how


def fold_autonym(name: str) -> str | None:
    """`Ligilactobacillus aviarius subsp. aviarius` -> `Ligilactobacillus aviarius`.

    Structural: the subspecies epithet must equal the species epithet. Nothing else folds.
    """
    m = re.fullmatch(r"([A-Z][a-z]+) ([a-z][a-z-]+) subsp\. ([a-z][a-z-]+)", name or "")
    return f"{m.group(1)} {m.group(2)}" if m and m.group(2) == m.group(3) else None


# --------------------------------------------------------------------------------------
# NCBI
# --------------------------------------------------------------------------------------

_ORGANISM_SUFFIX = re.compile(r"\s\((?:firmicutes|bacteria|[a-z ]+)\)\s*$")
_GENUS = re.compile(r"[A-Z][a-z]+")
_EPITHET = re.compile(r"[a-z][a-z-]+")


def parse_organism(organism: str) -> str | None:
    """Parse the name structurally from the raw `Organism` string.

    `Organism` is '<Genus> <species>[ subsp. <x>][ <strain string>] (firmicutes)'. The
    strain string is never parsed; it is discarded. Returns None where the first two words are not
    a capitalised word and a lower-case epithet: 'Candidatus ...', '[Lactobacillus] timonensis',
    'Lactobacillus sp. X', 'uncultured Lactobacillus'. A string of that shape that is no name,
    such as 'Lactobacillaceae bacterium', is returned as it stands, and the LPSN lookup finds no
    record for it.
    """
    o = _ORGANISM_SUFFIX.sub("", organism)
    t = o.split()
    if len(t) < 2 or t[0] == "Candidatus":
        return None
    if not _GENUS.fullmatch(t[0]) or not _EPITHET.fullmatch(t[1]):
        return None
    if t[1] == "sp.":
        return None
    if len(t) >= 4 and t[2] == "subsp." and _EPITHET.fullmatch(t[3]):
        return f"{t[0]} {t[1]} subsp. {t[3]}"
    return f"{t[0]} {t[1]}"


def from_type_class(raw: Any) -> str:
    """The four-valued enum, mapped through a closed vocabulary.

    `PropertyList` carries the token 'from-type' for every record with a non-empty
    FromType, including 'assembly from heterotypic synonym type material' and
    'not used as type'. Reading that token as a boolean promotes assemblies that are not
    type material for the name they are filed under.
    """
    return lib.enum_value(raw, schemas.FROM_TYPE, "FromType")


def load_assemblies(path: str) -> list[dict]:
    recs = json.load(open(path))
    for r in recs:
        lib.norm_accession(r["AssemblyAccession"])
        # NCBI Datasets leaves a contamination of 0 out of its answer. A genome with a completeness was tested.
        if r.get("CheckmCompleteness") and not r.get("CheckmContamination"):
            r["CheckmContamination"] = "0"
    cores = collections.Counter(lib.accession_core(r["AssemblyAccession"]) for r in recs)
    dupes = lib.stable_sorted(c for c, n in cores.items() if n > 1)
    if dupes:
        raise lib.LactoError(
            f"{len(dupes)} numeric accession cores carry >1 record, e.g. {dupes[:3]}. "
            f"GCA and GCF of one assembly must be deduplicated on the core."
        )
    return recs


@dataclass(frozen=True)
class Verdict:
    label: str        # type | non_type | unassigned
    reason: str       # from schemas.LEDGER_REASON
    lpsn_id: int | None
    relation: str     # self | homotypic | autonym_fold | heterotypic | undetermined | ''


def classify(rec: dict, idx: LpsnIndex) -> Verdict:
    """Label one assembly. Every assembly gets a label and a reason; none is dropped."""
    cls = from_type_class(rec["FromType"])
    name = parse_organism(rec["Organism"])

    if name is None:
        return Verdict("unassigned", "organism name is not a binomial", None, "")

    ids, cid, how = idx.lookup_name(name)
    if how == "absent":
        return Verdict("unassigned", "organism name has no LPSN record", None, "")
    if how == "out_of_family":
        return Verdict("unassigned", "organism name resolves outside the family", None, "")
    if cid is None:
        return Verdict("unassigned", "organism name resolves to a name that is out of scope", None, "")

    if cls == "heterotypic_synonym_type":
        # NCBI itself says this is type material of a *different* strain.
        return Verdict("non_type", schemas.HET_ENUM_REASON, cid, "heterotypic")
    if cls == "non_type":
        return Verdict("non_type", "not type material", cid, "")

    # cls == 'type'. Now: is the name it was filed under a heterotypic synonym of `cid`?
    correct = idx.in_scope[cid]
    ts_c = type_strain_names(correct)
    ts_n: set[str] = set()
    for i in ids:
        ts_n |= type_strain_names(idx.recs[i])

    # A folded name resolves to the ids of its species. Where those ids contain `cid`, the fold
    # reached the correct name itself, and the fold is recorded before the `cid in ids` test, which
    # would report 'self'. Where they do not, the folded species is a synonym of `cid`, and the
    # type-strain test below decides between homotypic and heterotypic, as for an exact name.
    if how == "autonym_fold" and cid in ids:
        return Verdict("type", "type material recovered by autonym fold", cid, "autonym_fold")
    if cid in ids:
        return Verdict("type", "type material for its own name", cid, "self")
    if not ts_n or not ts_c:
        # LPSN holds no type-strain name for this code, so the relation cannot be established in
        # either direction. The verdict abstains and carries the reason with it.
        return Verdict(
            "non_type", "type material for a name with no type strain names in LPSN", cid, "undetermined"
        )
    if ts_n & ts_c:
        return Verdict("type", "type material for a homotypic synonym's correct name", cid, "homotypic")
    return Verdict(
        "non_type", schemas.HET_NAME_REASON, cid, "heterotypic"
    )


def read_ani_report(path: str) -> dict[str, dict]:
    """assembly accession core -> the row of NCBI's ANI report."""
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    out = {lib.accession_core(r["genbank-accession"]): r for r in rows}
    lib.require(len(out) == len(rows), "the ANI report names one assembly twice")
    return out


def astray_type_genomes(type_genomes, report: dict[str, dict]) -> frozenset[str]:
    """The accession cores of the type genomes whose closest other type genome, by NCBI's ANI, belongs to another type
    strain. Where a type strain has further genomes, such a genome is filed under the wrong name. Where it has none,
    it is the only choice, and the rank changes nothing.

    type_genomes: (accession, lpsn_id) of every genome NCBI flags as type material, also those below the CheckM limits.
    report: read_ani_report()."""
    strain = {lib.accession_core(a): i for a, i in type_genomes}
    closest = {c: report.get(c, {}).get("best-match-type-assembly", "") for c in strain}
    return frozenset(c for c, b in closest.items()
                     if lib.is_accession(b) and strain.get(lib.accession_core(b), strain[c]) != strain[c])


# Genomes of one type strain agree at this ANI over nearly all of both. The closest two type strains lie at 99.1%.
SAME_STRAIN_ANI = 99.9
SAME_STRAIN_COVERAGE = 90.0


def genomes_of_another_strain(type_genomes, report: dict[str, dict]) -> dict[str, str]:
    """The accession cores of the genomes NCBI flags as type material of one name that are genomes of another type strain, each
    with the one it agrees with: its closest, by the rule of astray_type_genomes, at the ANI of two genomes of one strain.
    That one must lie closest to a genome of its own strain. With one genome on each side nothing says which is misfiled."""
    astray = astray_type_genomes(type_genomes, report)
    out = {}
    for c in lib.stable_sorted(astray):
        r = report[c]
        other = lib.accession_core(r["best-match-type-assembly"])
        if (other not in astray and float(r["best-match-type-ANI"]) >= SAME_STRAIN_ANI
                and min(float(r["best-match-type-qcoverage"]), float(r["best-match-type-scoverage"])) >= SAME_STRAIN_COVERAGE):
            out[c] = other
    return out


def rank_type_genome(rec: dict, astray=frozenset()) -> tuple:
    """The declared order for choosing among several type genomes of one name.

    0. one that lies closer to another type strain last. astray: astray_type_genomes()
    1. CheckM-confirmed high-quality before CheckM-unknown (a missing value is assumed worst,
       so a genome with confirmed-good CheckM replaces one carrying no value)
    2. RefSeq before GenBank
    3. Complete Genome > Chromosome > Scaffold > Contig
    4. higher ContigN50
    5. lowest numeric accession core   <- deterministic, total
    """
    acc = rec["AssemblyAccession"]
    checkm_confirmed = 0 if passes_mimag(rec.get("CheckmCompleteness", ""),
                                         rec.get("CheckmContamination", "")) == "true" else 1
    is_refseq = 0 if acc.startswith("GCF_") else 1
    status = lib.enum_value(rec["AssemblyStatus"], schemas.ASSEMBLY_STATUS_RANK, "AssemblyStatus")
    n50 = -int(rec["ContigN50"] or 0)
    core = lib.accession_core(acc)
    return (core in astray, checkm_confirmed, is_refseq, status, n50, core)
