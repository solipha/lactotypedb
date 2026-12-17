#!/usr/bin/env python3
"""The novelty-hunting fallback, holding per-region 16S for the type strains that abstain from
the reference.

The reference holds one full-length 16S per type strain that has one. Some type
strains abstain (database_ledger.csv, status=abstained), so a query read from one of those species
matches nothing in the reference and reads as novel. That reports a gap in the reference as a
property of the query. No full-length sequence for them exists, and a complete amplicon region
often does. A 500 nt genome fragment can carry an intact V3-V4 while never qualifying as a
full-length reference entry.

The fallback is a second-pass screen. A read called novel against the reference is
checked against the fallback before the call is reported. It is never merged into the reference.
Its members failed the reference's own admission gates, and a region insert is not a full-length
type-strain sequence, so admitting them would change what the reference holds.
`fallback_never_in_reference` enforces the separation.

The three candidate sources are labelled:
  lpsn_partial   the LPSN type-strain 16S that emit rejected, on length, ambiguous bases or family
                 coherence, with the clause of the ledger reason that names it. A record rejected
                 on family coherence is below the family boundary and fails the coherence screen
                 here as well.
  insdc_partial  the INSDC type-strain 16S of a type strain LPSN gives no accession for, below the
                 MIN_16S_LEN full-length gate and flagged by NCBI as type material of that name.
  genome_frag    barrnap 16S loci from the type genome, each below the MIN_16S_LEN full-length
                 gate. Each is re-sliced here from the staged genome and checked against the sha256
                 operons.csv recorded, so a coordinate that no longer names those bytes goes to
                 FAIL rather than substituting different bytes silently.

Every candidate passes the same family-coherence screen the reference uses (emit.family_best_id
against the independent RefSeq NR_ Lactobacillaceae set, at the family boundary
emit.FAMILY_BOUNDARY). The screen carries a specific case. One abstention is a name reclassified out
of the family, whose sequence is a sound 16S of an organism outside it. Admitting that sequence to a
novelty fallback would return a species call for a query that is genuinely unrepresented. The
exclusion comes from the measurement rather than from a hardcoded name, and the candidate is
deposited as an admitted=false row carrying its identity, so the artefact records the gap.

What the screen does not establish on a fragment. The identity is measured over the aligned part of
the query, so a short fragment is scored on whatever conserved stretch aligned, and short fragments
here score at the ceiling. A pass therefore means the sequence is not grossly divergent, which is
what catches the reclassified name. The same pass on a 155 nt fragment and on a 1442 nt gene are
not the same measurement, because the metric tracks divergence over only part of its range. The
consequence is bounded, because a fragment must carry a whole region before it can reach an output,
and `family_best_id` is deposited per candidate beside the length it was measured on.

Extraction rule. A region is the primer-flanked insert with the primers removed. The forward primer
site is located, the reverse complement of the reverse primer site is located in what remains, and
the insert is what lies between. A site is located by exact match, or by up to MAX_MISMATCH
mismatch, over the fully deambiguated primer. Partial-primer matching and alignment fallback are
both absent, so an extracted region is one whose two primer sites were found whole. A sequence
missing a site is dropped, as an amplicon study would miss it, and the per-region coverage is
reported.

The semantics are matched to unassigner 1.1.1's `trimragged` CompleteMatcher (Tanes 2024), which
built the classifier's region references, so the two artefacts cut the same boundary. This is an
independent implementation of that rule rather than a copy of that code, and the equivalence is
measured. `src/test_fallback.py` compares the two insert by insert against real trimragged output
and goes to FAIL on any difference. The partial and alignment stages are omitted, because those are
the two stages that emit an insert without having found a whole primer site.

Admission of an insert is a length test against the reference extracted by this same rule from the
deposited FASTA, per region. An insert is admitted where its length lies within the reference's own
[min, max] for that region. A truncated insert is shorter than that window and matches many
references at high identity, which in a novelty fallback returns a species call the fragment does
not support. The window is derived from the data in force on every run.

Outputs (all deterministic, all hashed into RUN.json by finalize.py):
  regions/README.md                 the rule above, beside the artefact it governs
  regions/fallback_pool.fasta       the candidate sequences, family-coherent, admitted
  regions/reference/<REGION>.fasta  the reference cut by this rule (the comparison set)
  regions/fallback/<REGION>.fasta   the abstained-species inserts that passed the length test
  tables/fallback_pool.csv          one row per candidate, admitted or not, with the reason
  tables/fallback_regions.csv       one row per candidate per region, with the reason
"""

from __future__ import annotations

import csv
import itertools
import os
import sys
import tempfile

import pandas as pd

import checks  # noqa: F401  -- importing it is the proof no check here is vacuous
import emit
import lib
import operons
import schemas
import snapshot

TABLES = snapshot.TABLES
OUT = snapshot.OUT
REGION_DIR = f"{OUT}/regions"
PRIMERS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "primers.tsv")

# ---- extraction parameters, each with its origin -------------------------------
#
# MAX_MISMATCH: parity with the `--max_mismatch 1` the classifier's extract_region.py passes to
# trimragged, which is what cut the region references this artefact is compared against. Not a
# tuned value; changing it changes what "the same boundary" means and breaks that parity.
MAX_MISMATCH = 1
#
# MIN_INSERT_LEN: parity with the same caller's `--min_trimmed_length 50` on the reverse stage.
# It is not the gate that decides admission: the per-region reference window below is strictly
# tighter for every region measured, and it is what `admitted` reflects.
MIN_INSERT_LEN = 50

# ---- IUPAC tables ---------------------------------------------------------------------------
# Expansion order is load-bearing, not cosmetic: where two expansions of one degenerate primer
# both occur in a sequence, the site chosen is the first in this enumeration, so these orders
# must match the tool the parity test compares against.
AMBIGUOUS_BASES = {
    "T": "T", "C": "C", "A": "A", "G": "G",
    "R": "AG", "Y": "TC", "M": "CA", "K": "TG", "S": "CG", "W": "TA",
    "H": "TCA", "B": "TCG", "V": "CAG", "D": "TAG", "N": "TCAG",
}
# The ambiguity code for every base except the key, which is the mismatch expansion.
AMBIGUOUS_BASES_COMPLEMENT = {"T": "V", "C": "D", "A": "B", "G": "H"}
COMPLEMENT_BASES = {"T": "A", "C": "G", "A": "T", "G": "C"}

_LABELS = ("Exact", "Complete, 1 mismatch", "Complete, 2 mismatches", "Complete, 3 mismatches")


def deambiguate(seq: str) -> list[str]:
    """Every literal ACGT sequence a degenerate primer stands for, in expansion order."""
    return ["".join(c) for c in itertools.product(*(AMBIGUOUS_BASES[x] for x in seq))]


def revcomp_primer(seq: str) -> str:
    return "".join(COMPLEMENT_BASES[x] for x in reversed(seq))


def _with_n(query: str, idxs: tuple[int, ...]) -> str:
    """The query with a literal N at each mismatch position. N is not a wildcard here: it is the
    character that matches an N in the *reference*, which is how an IUPAC base in a deposited 16S
    is matched at all."""
    chars = list(query)
    for i in idxs:
        chars[i] = "N"
    return "".join(chars)


def query_tiers(queryset: list[str], max_mismatch: int) -> list[list[str]]:
    """One query list per mismatch tier, in the order the tiers are tried: every 0-mismatch
    query before any 1-mismatch query, so an exact site always wins over a near one."""
    tiers = []
    for n in range(max_mismatch + 1):
        qs: list[str] = []
        for query in queryset:
            for idxs in itertools.combinations(range(len(query)), n):
                qs.append(_with_n(query, idxs))
                chars = list(query)
                for i in idxs:
                    chars[i] = AMBIGUOUS_BASES_COMPLEMENT[chars[i]]
                qs.extend(deambiguate("".join(chars)))
        tiers.append(qs)
    return tiers


def find_site(seq: str, tiers: list[list[str]]) -> tuple[int, int, str] | None:
    """(start, end, how) of the primer site, or None. The first query in tier order that occurs
    anywhere wins, at its leftmost occurrence."""
    for n, qs in enumerate(tiers):
        for q in qs:
            i = seq.find(q)
            if i > -1:
                return i, i + len(q), _LABELS[n]
    return None


def cut_region(seq: str, fwd_tiers, rev_tiers) -> tuple[str | None, str, str]:
    """The primer-flanked insert, or None with the reason in the returned labels."""
    f = find_site(seq, fwd_tiers)
    if f is None:
        return None, "unmatched", "not_run"
    rest = seq[f[1]:]
    r = find_site(rest, rev_tiers)
    if r is None:
        return None, f[2], "unmatched"
    insert = rest[: r[0]]
    if len(insert) < MIN_INSERT_LEN:
        return None, f[2], "below_min_insert_len"
    return insert, f[2], r[2]


def load_primers(path: str = PRIMERS_TSV) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    lib.require_nonempty(rows, f"{path} defines no region")
    for r in rows:
        for k in ("region", "fwd_primer", "rev_primer"):
            if not r.get(k):
                raise lib.LactoError(f"{path}: row {r} is missing {k}")
    return sorted(rows, key=lambda r: r["region"])


def region_tiers(prim: dict) -> tuple[list[list[str]], list[list[str]]]:
    """The forward tiers, and the reverse tiers on the sense strand. The reverse primer binds the
    antisense strand, so its site on the sense sequence is its reverse complement. The complement is
    taken on each expansion before the mismatch tiers are built, as the tool does."""
    fwd = query_tiers(deambiguate(prim["fwd_primer"]), MAX_MISMATCH)
    rev = query_tiers([revcomp_primer(q) for q in deambiguate(prim["rev_primer"])], MAX_MISMATCH)
    return fwd, rev


# ---- the candidate pool ---------------------------------------------------------------------


def abstained_codes(ledger: pd.DataFrame) -> pd.DataFrame:
    a = ledger[ledger["status"] == "abstained"].copy()
    lib.run_check("abstentions_carry_a_reason", a)
    return a.sort_values("lpsn_id")


def _core(acc: str) -> str:
    """The accession without its version suffix. LPSN publishes 'LC495593' and the frozen FASTA
    is keyed 'LC495593.1', so the two sides must be normalised into one key space before any
    lookup. This is the rule emit.py applies too, a split
    on the version separator, never a shared string stem."""
    return acc.split(".")[0]


def _excluded_at_acquisition() -> set[str]:
    """The accessions the 16S acquisition fetched and rejected as not gene-length, from the
    snapshot's own manifest. This is what separates "LPSN named a record that is not a gene"
    from "the lookup is broken": the first is recorded upstream, the second is not."""
    mf = os.path.join(os.path.dirname(snapshot.path("nucleotide")), "manifest.json")
    if not os.path.exists(mf):
        return set()
    import json
    with open(mf, encoding="utf-8") as fh:
        return {_core(a) for a in json.load(fh).get("excluded_not_gene_length", [])}


def lpsn_candidates(codes: pd.DataFrame, abst: pd.DataFrame) -> list[dict]:
    """The LPSN type-strain 16S of each abstaining code, where the frozen snapshot holds bytes
    for it. An accession with no bytes is only acceptable when the acquisition manifest records
    it as fetched-and-rejected; otherwise the lookup itself has failed, and that is raised rather
    than written into a reason column where it would read as a property of the data."""
    seqs = {h.split()[0]: s.upper() for h, s in lib.read_fasta(snapshot.path("nucleotide"))}
    by_core: dict[str, str] = {}
    for k in lib.stable_sorted(seqs):
        # Two records sharing a core would make the first hit an arbitrary choice.
        if _core(k) in by_core:
            raise lib.LactoError(
                f"two 16S records share the accession core {_core(k)!r}: "
                f"{by_core[_core(k)]!r} and {k!r}; the lookup would resolve one key to two objects")
        by_core[_core(k)] = k
    excluded = _excluded_at_acquisition()
    acc_by_id = dict(zip(codes["lpsn_id"].astype(str),
                         codes["lpsn_16s_accession"].fillna("").astype(str)))
    out, resolved = [], []
    for r in abst.itertuples(index=False):
        name = getattr(r, "name")
        acc = acc_by_id.get(str(r.lpsn_id), "")
        key = by_core.get(_core(acc)) if acc else None
        resolved.append((name, acc, key or "", bool(acc) and _core(acc) in excluded))
        if not acc:
            out.append(dict(lpsn_id=str(r.lpsn_id), name=name, source="lpsn_partial",
                            accession="", locus="", seq=None,
                            note="LPSN publishes no 16S accession"))
            continue
        if key is None:
            out.append(dict(lpsn_id=str(r.lpsn_id), name=name, source="lpsn_partial",
                            accession=acc, locus="", seq=None,
                            note="LPSN names a record the 16S acquisition fetched and rejected "
                                 "as not gene-length; there is no gene sequence to cut"))
            continue
        seq = seqs[key]
        # The reason is the clause emit wrote into the ledger for this record, so the pool and the
        # ledger state one reason, the one the reference applied.
        clause = [c for c in str(r.reason).split("; ") if _core(acc) in c]
        if len(clause) != 1:
            raise lib.LactoError(f"the ledger reason for {name} names the LPSN record {acc} in "
                                 f"{len(clause)} clauses, not one: {r.reason!r}")
        out.append(dict(lpsn_id=str(r.lpsn_id), name=name, source="lpsn_partial",
                        accession=key, locus="", seq=seq,
                        note=f"rejected by the reference's admission rule: {clause[0]}"))
    lib.run_check("fallback_lpsn_accessions_resolve", resolved)
    n_res = sum(1 for _n, a, k, _e in resolved if a and k)
    print(f"  LPSN accessions: {n_res} resolved to bytes, "
          f"{sum(1 for _n, a, k, e in resolved if a and not k and e)} rejected upstream as not "
          f"gene-length, {sum(1 for _n, a, _k, _e in resolved if not a)} not published")
    return out


def insdc_candidates(abst: pd.DataFrame) -> list[dict]:
    """The INSDC type-strain 16S of each abstaining code, where the snapshot holds one. emit.py
    admits every verified full-length record, so a record met here is below the length gate."""
    insdc = emit._load_insdc_16s() or {}
    out = []
    for r in abst.itertuples(index=False):
        rec = insdc.get(str(r.lpsn_id))
        if rec is None:
            continue
        n = len(rec["seq"])
        if n >= operons.MIN_16S_LEN:
            raise lib.LactoError(f"{r.name} abstains although the snapshot holds the {n} nt INSDC "
                                 f"type-strain 16S {rec['accession']}")
        out.append(dict(lpsn_id=str(r.lpsn_id), name=r.name, source="insdc_partial",
                        accession=rec["accession"], locus="", seq=rec["seq"],
                        note=f"INSDC type-strain 16S, {n} nt, below the {operons.MIN_16S_LEN} nt "
                             f"full-length gate"))
    print(f"  INSDC type-strain 16S below the full-length gate: {len(out)}")
    return out


def genome_candidates(op: pd.DataFrame, abst: pd.DataFrame) -> list[dict]:
    """Every barrnap 16S locus of an abstaining code's type genomes, re-sliced from the staged
    genome and verified against the sha256 operons.csv recorded for it. The recorded hash is not
    trusted as provenance: it is recomputed from the bytes the coordinates name."""
    names = set(abst["name"])
    rows = op[(op["name"].isin(names)) & (op["extraction_method"] == "barrnap")].copy()
    rows["length"] = rows["length"].astype(int)
    id_by_name = dict(zip(abst["name"], abst["lpsn_id"].astype(str)))
    contigs: dict[str, dict[str, str]] = {}
    out, verified = [], []
    for r in rows.sort_values(["name", "accession", "locus"]).itertuples(index=False):
        path = lib.staged_genome_path(r.accession)
        if r.accession not in contigs:
            if path is None:
                raise lib.LactoError(
                    f"{lib.GENOME_DIR}/{r.accession}.fna[.gz] absent: the fallback re-slices the "
                    f"staged genome and cannot take the operons.csv hash on trust. "
                    f"Run stage before fallback.")
            contigs[r.accession] = {h.split()[0]: s.upper()
                                    for h, s in lib.read_fasta(path)}
        seq = contigs[r.accession][r.contig][int(r.start) - 1:int(r.end)]
        if r.strand == "-":
            seq = operons.revcomp(seq)
        verified.append((f"{r.accession}:{r.locus}", lib.sha256_seq(seq), r.sha256, len(seq),
                         int(r.length)))
        out.append(dict(lpsn_id=id_by_name[r.name], name=r.name, source="genome_frag",
                        accession=r.accession, locus=r.locus, seq=seq,
                        note=f"barrnap locus, {len(seq)} nt, below the "
                             f"{operons.MIN_16S_LEN} nt full-length gate"))
    lib.run_check("fallback_fragment_bytes_match_operons_hash", verified)
    print(f"  genome fragments re-sliced and hash-verified: {len(verified)}")
    return out


def screen_family(cands: list[dict]) -> None:
    """Set family_best_id and coherence on every candidate carrying bytes, using the reference's
    own screen. A measured value below the family boundary is a confirmed failure and rejects; no
    measured value at all is 'unknown' and does not admit (absence never rescues, and never on
    its own condemns, so it is recorded as unknown rather than as a pass or a fail)."""
    with_seq = [c for c in cands if c["seq"] is not None]
    by_sha = {lib.sha256_seq(c["seq"]): c["seq"] for c in with_seq}
    with tempfile.TemporaryDirectory() as wd:
        best = emit.family_best_id(by_sha, wd)
    for c in cands:
        if c["seq"] is None:
            c["family_best_id"], c["coherence"] = "", "no_sequence"
            continue
        v = best[lib.sha256_seq(c["seq"])]
        c["family_best_id"] = f"{v:.1f}"
        if v <= 0.0:
            c["coherence"] = "unknown"
        elif v >= emit.FAMILY_BOUNDARY:
            c["coherence"] = "pass"
        else:
            c["coherence"] = "fail"
    n = {k: sum(1 for c in cands if c["coherence"] == k)
         for k in ("pass", "fail", "unknown", "no_sequence")}
    print(f"  family coherence (family boundary {emit.FAMILY_BOUNDARY}%): {n}")


def seq_id(c: dict) -> str:
    """The FASTA id of a candidate: species, source, and the record it came from. Species first
    so a consumer can derive the name by splitting on '|', and never from a filename."""
    return "|".join([c["name"].replace(" ", "_"), c["source"],
                     c["accession"] or "none", c["locus"] or "whole"])


# ---- main -----------------------------------------------------------------------------------


def main() -> int:
    lib.assert_deterministic_env()
    lib.provenance(sys.modules[__name__])

    ledger = lib.read_table(f"{TABLES}/database_ledger.csv")
    codes = lib.read_table(f"{TABLES}/codes.csv")
    op = lib.read_table(f"{TABLES}/operons.csv")
    primers = load_primers()
    print(f"regions defined in {PRIMERS_TSV}: "
          f"{', '.join(p['region'] for p in primers)}")

    abst = abstained_codes(ledger)
    print(f"\nabstaining type strains to serve: {len(abst)}")
    for r in abst.itertuples(index=False):
        print(f"  {r.name}")

    cands = lpsn_candidates(codes, abst) + insdc_candidates(abst) + genome_candidates(op, abst)
    screen_family(cands)
    for c in cands:
        c["admitted"] = c["coherence"] == "pass"
        c["seq_id"] = seq_id(c) if c["admitted"] else ""
    admitted = [c for c in cands if c["admitted"]]
    lib.run_check("fallback_excludes_out_of_family", cands)
    print(f"  pool: {len(admitted)} sequences over "
          f"{len({c['name'] for c in admitted})} of {len(abst)} abstaining species")

    # ---- pool table and FASTA -------------------------------------------------------------
    os.makedirs(REGION_DIR, exist_ok=True)
    pool_rows = [{
        "lpsn_id": c["lpsn_id"], "name": c["name"], "source": c["source"],
        "accession": c["accession"], "locus": c["locus"],
        "length": str(len(c["seq"])) if c["seq"] is not None else "",
        "n_ambiguous": str(operons.n_ambiguous(c["seq"])) if c["seq"] is not None else "",
        "family_best_id": c["family_best_id"], "coherence": c["coherence"],
        "admitted": "true" if c["admitted"] else "false",
        "sha256": lib.sha256_seq(c["seq"]) if c["seq"] is not None else "",
        "seq_id": c["seq_id"], "reason": c["note"],
    } for c in cands]
    ph = lib.write_table(pd.DataFrame(pool_rows, columns=schemas.FALLBACK_POOL.columns),
                         f"{TABLES}/fallback_pool.csv", schemas.FALLBACK_POOL)
    print(f"fallback_pool.csv  {len(pool_rows)} rows  sha256 {ph[:16]}")
    pool_fa = f"{REGION_DIR}/fallback_pool.fasta"
    fh = lib.write_fasta(lib.stable_sorted((c["seq_id"], c["seq"]) for c in admitted),
                         pool_fa, wrap=0)
    print(f"fallback_pool.fasta  {len(admitted)} sequences  sha256 {fh[:16]}")

    ref_recs = lib.read_fasta(f"{OUT}/lactotypedb.fasta")
    lib.run_check("fallback_never_in_reference",
                  ({lib.sha256_seq(s) for _, s in ref_recs},
                   {lib.sha256_seq(c["seq"]) for c in admitted}))

    # ---- per-region extraction ------------------------------------------------------------
    os.makedirs(f"{REGION_DIR}/reference", exist_ok=True)
    os.makedirs(f"{REGION_DIR}/fallback", exist_ok=True)
    reg_rows: list[dict] = []
    print(f"\n{'region':8s} {'ref n':>6s} {'ref insert len':>16s}   fallback species admitted")
    windows = {}
    for p in primers:
        reg = p["region"]
        fwd_t, rev_t = region_tiers(p)

        # the comparison set: the deposited reference, cut by this same rule
        ref_ins = []
        for head, s in ref_recs:
            ins, _, _ = cut_region(s.upper(), fwd_t, rev_t)
            if ins is not None:
                ref_ins.append((head, ins))
        lib.require_nonempty(ref_ins, f"{reg}: the rule extracted nothing from the reference")
        lens = lib.stable_sorted(len(s) for _, s in ref_ins)
        lo, hi = lens[0], lens[-1]
        windows[reg] = (len(ref_ins), lo, hi)
        lib.write_fasta(lib.stable_sorted(ref_ins), f"{REGION_DIR}/reference/{reg}.fasta", wrap=0)
        by_bytes: dict[str, set[str]] = {}
        for head, s in ref_ins:
            by_bytes.setdefault(s, set()).add(lib.fasta_name(head).split(" subsp. ")[0])

        # the fallback
        keep = []
        for c in admitted:
            ins, fwd_how, rev_how = cut_region(c["seq"], fwd_t, rev_t)
            ok = ins is not None and lo <= len(ins) <= hi
            if ins is not None:
                note = ("admitted" if ok else
                        f"insert {len(ins)} nt outside the reference window {lo}-{hi}: truncated")
            else:
                note = f"no complete region: forward {fwd_how}, reverse {rev_how}"
            reg_rows.append({
                "region": reg, "lpsn_id": c["lpsn_id"], "name": c["name"],
                "source": c["source"], "accession": c["accession"], "locus": c["locus"],
                "seq_id": c["seq_id"],
                "insert_len": str(len(ins)) if ins is not None else "",
                "ref_n": str(len(ref_ins)), "ref_min": str(lo), "ref_max": str(hi),
                "fwd_match": fwd_how, "rev_match": rev_how,
                "admitted": "true" if ok else "false",
                "n_identical_reference_species": str(len(by_bytes.get(ins, ()))) if ok else "",
                "sha256": lib.sha256_seq(ins) if ins is not None else "",
                "reason": note,
            })
            if ok:
                keep.append((f"{c['seq_id']}|region={reg}", ins))
        lib.write_fasta(lib.stable_sorted(keep), f"{REGION_DIR}/fallback/{reg}.fasta", wrap=0)
        spp = lib.stable_sorted({lib.fasta_name(k) for k, _ in keep})
        print(f"{reg:8s} {len(ref_ins):6d} {f'{lo}-{hi}':>16s}   {len(spp)}: "
              f"{', '.join(s.split()[0][:4] + '. ' + s.split()[1][:14] for s in spp)}")

    lib.run_check("fallback_insert_within_reference_window", reg_rows)
    rh = lib.write_table(pd.DataFrame(reg_rows, columns=schemas.FALLBACK_REGIONS.columns),
                         f"{TABLES}/fallback_regions.csv", schemas.FALLBACK_REGIONS)
    n_ok = sum(1 for r in reg_rows if r["admitted"] == "true")
    print(f"\nfallback_regions.csv  {len(reg_rows)} rows  sha256 {rh[:16]}")
    print(f"inserts admitted {n_ok}, rejected {len(reg_rows) - n_ok}")

    cells = {(r["name"], r["region"]) for r in reg_rows if r["admitted"] == "true"}
    print(f"species x region cells filled: {len(cells)} of "
          f"{len(abst) * len(primers)} ({len(abst)} abstaining species x {len(primers)} regions)")

    write_readme(primers, windows)
    return 0


def write_readme(primers: list[dict], windows: dict[str, tuple[int, int, int]]) -> None:
    """The rule, beside the artefact it governs. No wall-clock time: this file is hashed into
    RUN.json with everything else."""
    L = [
        "# Per-region 16S for the abstaining type strains",
        "",
        "Generated by `src/fallback.py` (`bash src/run.sh fallback`). Do not edit; it is",
        "regenerated on every build and its sha256 is recorded in `RUN.json`.",
        "",
        "## What is here",
        "",
        "- `fallback_pool.fasta` the candidate sequences that passed the family-coherence screen",
        "  the reference itself uses: LPSN type-strain 16S the reference rejected for length or",
        "  ambiguous bases, INSDC type-strain 16S below the full-length gate, and sub-full-length",
        "  barrnap 16S loci from the type genomes.",
        "- `reference/<REGION>.fasta` the deposited reference cut by the rule below. This is the",
        "  comparison set, and the source of each region's admission window.",
        "- `fallback/<REGION>.fasta` the abstaining species' inserts for that region.",
        "",
        "## The rule",
        "",
        "A region is the primer-flanked insert with the primers removed. The forward primer site",
        "is located in the sequence; the reverse primer's site is its reverse complement, located",
        "in what remains; the insert is what lies between. A site is located by exact match, or",
        f"by up to {MAX_MISMATCH} mismatch, over the fully deambiguated primer. There is no",
        "partial-primer match and no alignment fallback, so an extracted region is one whose",
        "both primer sites were found whole. A sequence missing a site is dropped.",
        "",
        "An insert is admitted only if its length lies inside the reference's own [min, max] for",
        "that region, measured on this run. A truncated insert is shorter than that window and",
        "matches many references at high identity, so the window excludes it.",
        "",
        "## How to use it",
        "",
        "These files are not part of the reference. The amplicon workflow",
        "(`workflow/classify_amplicons.sh`) applies them at its step 3: every query it files in",
        "the family is searched against the `fallback/<REGION>.fasta` of its region, before the",
        "other artefact filters and at the identity of the step 2 rule-out. A matched name joins",
        "the query's compatible set, and the workflow's reporting rule then applies to that set",
        "as to any other. An abstaining type strain with no insert at a",
        "region is searched there through the rrn copies of its type genome that the workflow's",
        "multicopy set holds. Do not concatenate these files into the reference. Their members",
        "failed the reference's admission gates, and a region insert is not a full-length",
        "type-strain sequence.",
        "",
        "In every FASTA here the species name is the first `|`-delimited field of the header, with `_`",
        "for each space. The remaining fields differ between",
        "the two. A `reference/` header is the deposited FASTA's own header, unchanged, so a",
        "consumer can join it back to `tables/representatives.csv`. A `fallback/` header is",
        "`species|source|accession|locus|region=<REGION>`. A species may appear more than once in",
        "one region file, once per candidate that yielded a complete insert. Where two candidates",
        "of one species disagree, both are emitted, because the disagreement is a property of the",
        "species' records that choosing one would hide.",
        "",
        "A `pass` in the pool's `coherence` column means the sequence is not grossly divergent",
        "from the family. On a short fragment that is a weak statement, because the identity is",
        "measured over whatever aligned. Read it beside the candidate's `length`.",
        "",
        "`tables/fallback_regions.csv` carries `n_identical_reference_species` per admitted",
        "insert, the number of reference species whose insert for that region is byte-identical.",
        "Where it is greater than zero the region cannot separate that species from those, and a",
        "hit against the fallback there is not an identification.",
        "",
        "## Regions and reference coverage on this build",
        "",
        "| region | forward | reverse | reference inserts | insert length |",
        "|---|---|---|---|---|",
    ]
    for p in primers:
        n, lo, hi = windows[p["region"]]
        L.append(f"| {p['region']} | {p['fwd_name']} | {p['rev_name']} | {n} | {lo}-{hi} |")
    L += ["", "Primers and their citations: `src/primers.tsv`.", ""]
    path = f"{REGION_DIR}/README.md"
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    print(f"wrote {path}")


if __name__ == "__main__":
    sys.exit(main())
