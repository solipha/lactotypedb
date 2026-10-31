#!/usr/bin/env python3
"""Supplement stage: operon concordance, and the whole database as one workbook.

    bash src/run.sh supplement        (also runs inside `run.sh pipeline`, before finalize)

Two outputs, with different roles on purpose:

  outputs/<version>/tables/operon_concordance.csv   a deterministic build table, hashed into
                                                    RUN.json by finalize like every other table.
  outputs/<version>/lactotypedb_<version>.xlsx      the entire database as one browsable
                                                    workbook, a convenience rendering of the
                                                    tables above.

The workbook is written deterministically (see _save_deterministic), so it is byte-identical on
every run of the locked environment and ships in version control without churn. It is a rendering,
not a datum, so it is left out of RUN.json. The CSV tables are the reproducibility
contract.

openpyxl is needed only for the workbook. If it is absent the concordance table is still written
and a one-line install hint is printed, so a missing rendering library never fails the build.

OPERON CONCORDANCE - what and how. One number per taxon: the percent identity between the 16S
LactoTypeDB deposited for a species and the 16S accession LPSN records for that species' type
strain. The build has two independent routes to a species' 16S (extract from the type genome, or
take the LPSN accession); where a species carries both they should agree, and this measures the
agreement. Method is the EzBioCloud / Kim 2014 convention - a global pairwise alignment with
terminal gaps excluded and internal gaps counted as differences - reimplemented in Biopython
because the EzBioCloud server is web-only. This is the convention on which the 98.65% species
threshold rests.

The identity function is asserted on five synthetic cases with known answers, and the lpsn_16s
tier records - whose deposited sequence is the LPSN accession - are a positive control that must
read ~100%. Either can FAIL: a metric that cannot fail proves nothing.
"""
from __future__ import annotations

import csv
import datetime
import io
import os
import re
import statistics as st
import sys
import zipfile

from Bio import Align

import snapshot
from emit import FAMILY_BOUNDARY

OUT = snapshot.OUT                    # the active build's output root (outputs/<version> or <date>)
TABLES = snapshot.TABLES              # the active build's tables/
EMITTED = f"{OUT}/lactotypedb.fasta"
CONCORDANCE_CSV = f"{TABLES}/operon_concordance.csv"
XLSX = f"{OUT}/lactotypedb_{snapshot.BUILD_ID}.xlsx"

SPECIES_BOUNDARY = 98.65              # Kim 2014, the threshold the build applies elsewhere

_FIXED_DT = datetime.datetime(2020, 1, 1, 0, 0, 0)   # a constant stamp, so the .xlsx is reproducible
_FIXED_ISO = "2020-01-01T00:00:00Z"


def _save_deterministic(wb, path):
    """Write the workbook so two runs on the same locked environment produce byte-identical
    output. openpyxl otherwise stamps the wall-clock into docProps/core.xml and into every ZIP
    member's modification time; both are pinned here, and members are written in sorted order.
    Order and time are the two classic sources of a non-reproducible artefact, and removing both
    lets the .xlsx ship in version control without churn. It is still a rendering, so it is not
    hashed into RUN.json; the tables are the reproducibility contract."""
    wb.properties.created = _FIXED_DT
    wb.properties.modified = _FIXED_DT
    buf = io.BytesIO()
    wb.save(buf)
    buf.seek(0)
    with zipfile.ZipFile(buf, "r") as src:
        names = sorted(src.namelist())
        blobs = {n: src.read(n) for n in names}
    if "docProps/core.xml" in blobs:                 # pin the timestamp inside the XML too
        xml = blobs["docProps/core.xml"].decode("utf-8")
        for tag in ("created", "modified"):
            xml = re.sub(rf"(<dcterms:{tag}[^>]*>)[^<]+(</dcterms:{tag}>)",
                         rf"\g<1>{_FIXED_ISO}\g<2>", xml)
        blobs["docProps/core.xml"] = xml.encode("utf-8")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as dst:
        for n in names:
            zi = zipfile.ZipInfo(n, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o644 << 16
            dst.writestr(zi, blobs[n])


# --------------------------------------------------------------------------- operon concordance

def _aligner():
    a = Align.PairwiseAligner()
    a.mode = "global"
    a.match_score = 1.0
    a.mismatch_score = -1.0
    a.open_gap_score = -2.0
    a.extend_gap_score = -1.0
    a.end_gap_score = 0.0             # terminal gaps free: a ragged 16S end is not a difference
    return a


ALN = _aligner()


def identity(a, b):
    """Percent identity, EzBioCloud / Kim 2014 convention: global alignment, terminal gaps
    excluded, internal gaps counted. Denominator is the internal aligned span; numerator is the
    identical columns within it."""
    al = ALN.align(a, b)[0]
    s1, s2 = al[0], al[1]
    n = len(s1)
    lo = 0
    while lo < n and (s1[lo] == "-" or s2[lo] == "-"):
        lo += 1
    hi = n
    while hi > lo and (s1[hi - 1] == "-" or s2[hi - 1] == "-"):
        hi -= 1
    span = hi - lo
    if span == 0:
        return 0.0
    matches = sum(1 for i in range(lo, hi) if s1[i] == s2[i])
    return matches / span * 100.0


def _selftest_identity():
    """Five cases with known answers. This is the check that stops a vacuous metric shipping."""
    S = "ACGTACGTACGTACGTACGTACGT"
    cases = [
        ("identical",              S, S,                       100.0),
        ("one internal mismatch",  S, S[:10] + "A" + S[11:],   (24 - 1) / 24 * 100),
        ("5-prime overhang",       S, "TTTTT" + S,             100.0),
        ("3-prime overhang",       S, S + "GGGGG",             100.0),
        ("one internal gap",       "ACGTACGTACGT", "ACGTAGTACGT", 11 / 12 * 100),
    ]
    for name, a, b, want in cases:
        got = identity(a, b)
        assert abs(got - want) < 1e-6, f"identity self-test FAILED on {name}: {got} != {want}"


def _read_fasta(path, key):
    recs, hdr, seq = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    recs[key(hdr)] = "".join(seq)
                hdr, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if hdr is not None:
        recs[key(hdr)] = "".join(seq)
    return recs


def _emitted_key(hdr):
    for field in hdr.split("|"):
        if field.startswith("lpsn="):
            return field[5:].strip()
    raise ValueError(f"no lpsn= field in emitted header: {hdr[:80]}")


def _core(acc):
    return acc.split(".")[0].strip()


def compute_concordance():
    """Write outputs/<version>/tables/operon_concordance.csv and return its rows."""
    _selftest_identity()
    with open(f"{TABLES}/representatives.csv", newline="", encoding="utf-8") as fh:
        reps = list(csv.DictReader(fh))
    with open(f"{TABLES}/codes.csv", newline="", encoding="utf-8") as fh:
        codes = {r["lpsn_id"]: r for r in csv.DictReader(fh)}
    by_id = _read_fasta(EMITTED, key=_emitted_key)
    lpsn_path = snapshot.rel_path("nucleotide", snapshot.snapshot_date())
    lpsn_seqs = {_core(k): v for k, v in _read_fasta(lpsn_path, key=lambda h: h.split()[0]).items()}

    # Every record with a deposited sequence and an LPSN 16S accession held in the frozen set,
    # any tier. The lpsn_16s tier is the positive control (its representative is the accession).
    rows = []
    for r in reps:
        acc = _core(codes.get(r["lpsn_id"], {}).get("lpsn_16s_accession", ""))
        seq = by_id.get(r["lpsn_id"].strip())
        if acc and seq and acc in lpsn_seqs:
            pid = identity(seq, lpsn_seqs[acc])
            rows.append({
                "lpsn_id": r["lpsn_id"], "name": r["name"], "tier": r["source"],
                "type_16s_accession": acc, "concordance_pct": f"{pid:.2f}",
                "below_species_boundary": "yes" if pid < SPECIES_BOUNDARY else "no",
            })

    # positive control: the lpsn_16s tier must self-compare to ~100%, or the mapping is wrong.
    ctrl = [x for x in rows if x["tier"] == "lpsn_16s"]
    bad = [x for x in ctrl if float(x["concordance_pct"]) < 99.9]
    assert ctrl, "no lpsn_16s positive control resolved"
    assert not bad, ("positive control FAILED - these representations ARE the LPSN record and "
                     f"must read ~100%: {[(x['name'], x['concordance_pct']) for x in bad[:5]]}")
    # non-vacuity where the reference case is present: the divergent P. cryptocerci must land
    # below the boundary. Conditional, so a different frozen snapshot is not forced to carry it.
    crypto = [x for x in rows if "cryptocerci" in x["name"]]
    if crypto:
        assert float(crypto[0]["concordance_pct"]) < SPECIES_BOUNDARY, \
            "P. cryptocerci did not land below the species boundary; the metric is suspect"

    rows.sort(key=lambda x: int(x["lpsn_id"]))   # canonical order for a deposited table
    os.makedirs(TABLES, exist_ok=True)
    with open(CONCORDANCE_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader(); w.writerows(rows)

    gen = [float(x["concordance_pct"]) for x in rows if x["tier"] == "genome"]
    print(f"  operon_concordance.csv  {len(rows)} records "
          f"({len(ctrl)} lpsn_16s controls all >=99.9%)")
    print(f"    genome-derived: median {st.median(gen):.2f}%, mean {st.mean(gen):.2f}%, "
          f"{sum(1 for g in gen if g >= SPECIES_BOUNDARY)}/{len(gen)} >= {SPECIES_BOUNDARY}%")
    return rows


# ------------------------------------------------------------------------------------ workbook

def _rd(rel):
    with open(f"{OUT}/{rel}", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _index(rows, key="lpsn_id"):
    return {r[key]: r for r in rows}


def build_workbook():
    """Render every table into outputs/<version>/lactotypedb_<version>.xlsx. Needs openpyxl."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("  workbook SKIPPED: openpyxl is not installed. The concordance table was written; "
              "for the .xlsx run `conda install -n lactotypedb openpyxl` (or `pip install "
              "openpyxl`) and re-run `bash src/run.sh supplement`.", file=sys.stderr)
        return False

    hdr_fill = PatternFill("solid", fgColor="E1E0D9")
    hdr_font = Font(bold=True, color="0B0B0B")

    def sheet(wb, title, rows, columns, notes=None):
        ws = wb.create_sheet(title)
        r0 = 1
        if notes:
            ws.cell(1, 1, notes).font = Font(italic=True, color="52514E")
            ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(1, len(columns)))
            r0 = 3
        for c, (header, _) in enumerate(columns, 1):
            cell = ws.cell(r0, c, header)
            cell.font, cell.fill = hdr_font, hdr_fill
            cell.alignment = Alignment(vertical="center", wrap_text=True)
        for i, row in enumerate(rows, 1):
            for c, (_, key) in enumerate(columns, 1):
                v = row.get(key, "")
                if v not in ("", None):
                    try:
                        v = int(v) if str(v).lstrip("-").isdigit() else (
                            float(v) if str(v).replace(".", "", 1).lstrip("-").isdigit() else v)
                    except (ValueError, AttributeError):
                        pass
                ws.cell(r0 + i, c, v)
        ws.freeze_panes = ws.cell(r0 + 1, 1)
        ws.auto_filter.ref = f"A{r0}:{get_column_letter(len(columns))}{r0 + len(rows)}"
        for c, (header, key) in enumerate(columns, 1):
            widest = max([len(str(header))] + [len(str(r.get(key, ""))) for r in rows[:400]])
            ws.column_dimensions[get_column_letter(c)].width = min(max(widest + 2, 9), 46)
        return ws

    universe = _rd("tables/database_universe_accounting.csv")
    codes = _index(_rd("tables/codes.csv"))
    reps_rows = _rd("tables/representatives.csv")
    reps = _index(reps_rows)
    repgen = _index(_rd("tables/representative_genome.csv"))
    ani = _index(_rd("tables/ani_coherence_type_genomes.csv"))
    concordance_rows = _rd("tables/operon_concordance.csv")
    concordance = {r["lpsn_id"]: r["concordance_pct"] for r in concordance_rows}

    # Structural invariants, not frozen counts: they hold for any snapshot, so a grown or shrunk
    # family recomputes correct numbers instead of tripping a stale target (accounting.py checks
    # the same universe the same way).
    ids = [r["lpsn_id"] for r in universe]
    assert len(ids) == len(set(ids)), "duplicate lpsn_id in the universe accounting"
    assert set(ids) == set(codes), (
        f"universe does not cover the codes exactly: only in universe {set(ids) - set(codes)}, "
        f"only in codes {set(codes) - set(ids)}")
    _represented = {r["lpsn_id"] for r in universe if r["status"] == "represented"}
    _abstained = {r["lpsn_id"] for r in universe if r["status"] == "abstained"}
    assert _represented | _abstained == set(ids), (
        "every code is represented or abstained; unexpected status "
        f"{set(r['status'] for r in universe) - {'represented', 'abstained'}}")
    assert _represented == set(reps), "the represented codes are not exactly the representatives table"
    assert _abstained == set(codes) - set(reps), (
        "the abstained codes are not exactly the codes with no representative")

    for r in universe:
        lid = r["lpsn_id"]
        for src, keys in ((codes, ("lpsn_status", "nomenclatural_status", "type_strain_names",
                                   "lpsn_16s_accession", "is_autonym")),
                          (reps, ("locus", "extraction_method", "n_copies",
                                  "intragenomic_spread", "sha256")),
                          (ani, ("n_type_genomes", "min_ani", "coherent_ge97", "coherent_ge95"))):
            hit = src.get(lid, {})
            for k in keys:
                r[k] = hit.get(k, "")
        g = repgen.get(lid, {})
        r["genome_accession"] = g.get("accession", "")
        r["genome_is_refseq"] = g.get("is_refseq", "")
        r["genome_assembly_status"] = g.get("assembly_status", "")
        r["genome_contig_n50"] = g.get("contig_n50", "")
        r["type_concordance"] = concordance.get(lid, "")

    # ---- workbook statistics, recomputed from the tables so no figure in the notes is hardcoded
    #      and the workbook stays correct for any snapshot -----------------------------------
    n_codes = len(universe)
    n_repr = sum(1 for r in universe if r["status"] == "represented")
    n_abst = sum(1 for r in universe if r["status"] == "abstained")
    distinct_16s = len({r["sha256"] for r in reps_rows})
    distinct_binomial = len({r["species_binomial"] for r in universe if r["status"] == "represented"})
    _multi = [r for r in reps_rows if int(r["n_copies"]) > 1]
    _nonident = [r for r in _multi if r["intragenomic_spread"] not in ("", "0")]
    _spreads = sorted(int(r["intragenomic_spread"]) for r in _nonident)
    _extreme = max(_multi, key=lambda r: int(r["intragenomic_spread"] or -1)) if _multi else None
    _gen = [float(c["concordance_pct"]) for c in concordance_rows if c["tier"] == "genome"]
    _uni = {x["lpsn_id"]: x for x in universe}
    _byseq: dict = {}
    for _lid, _seq in _read_fasta(EMITTED, key=_emitted_key).items():
        _byseq.setdefault(_seq, []).append(_lid)
    _ident_pairs = sorted(
        " / ".join(sorted(_uni.get(l, {}).get("name", l) for l in g))
        for g in _byseq.values()
        if len(g) > 1 and len({_uni.get(l, {}).get("species_binomial") for l in g}) > 1)

    wb = Workbook(); wb.remove(wb.active)

    sheet(wb, "Species", universe, [
        ("LPSN id", "lpsn_id"), ("Name", "name"), ("Rank", "rank"),
        ("Species binomial", "species_binomial"), ("Genus", "genus"),
        ("In database?", "status"), ("Reason if abstained", "reason"),
        ("Species representative?", "is_species_representative"),
        ("16S source tier", "source_tier"), ("16S accession", "accession"),
        ("Length (nt)", "length"), ("Ambiguous bases", "n_ambiguous"),
        ("Locus", "locus"), ("Extraction method", "extraction_method"),
        ("Copies in genome", "n_copies"), ("Intragenomic spread", "intragenomic_spread"),
        ("Type-strain 16S concordance (%)", "type_concordance"),
        ("Source genome", "genome_accession"), ("RefSeq?", "genome_is_refseq"),
        ("Assembly status", "genome_assembly_status"), ("Contig N50", "genome_contig_n50"),
        ("Type genomes available", "n_type_genomes"), ("Min within-species ANI", "min_ani"),
        ("ANI coherent >=97", "coherent_ge97"), ("ANI coherent >=95", "coherent_ge95"),
        ("LPSN status", "lpsn_status"), ("Nomenclatural status", "nomenclatural_status"),
        ("Type strain designations", "type_strain_names"),
        ("LPSN 16S accession", "lpsn_16s_accession"),
        ("Autonym?", "is_autonym"), ("Stale genus name", "stale_genus_name"),
        ("sha256 of sequence", "sha256"),
    ], notes=(f"All {n_codes} LPSN codes in scope for Lactobacillaceae. {n_repr} are represented "
              f"in the database; the {n_abst} abstentions carry an empty source tier and a stated "
              "reason. Blank provenance columns mean the code has no representative, not that the "
              "value is unknown. Type-strain 16S concordance is the percent identity between the "
              "deposited 16S and the LPSN 16S accession for the same type strain, by global "
              "alignment with terminal gaps excluded (EzBioCloud / Kim 2014 convention; "
              "src/supplement.py). Blank where no LPSN accession is held. For lpsn_16s-tier "
              "records the deposited sequence IS that accession, so the value is 100% by "
              "construction; the genome-derived records are the independent check."))

    sheet(wb, "Type genomes", _rd("tables/type_genome_ranking.csv"), [
        ("LPSN id", "lpsn_id"), ("Name", "name"), ("Rank in selection", "rank"),
        ("Assembly", "accession"), ("RefSeq?", "is_refseq"),
        ("Assembly status", "assembly_status"), ("Contig N50", "contig_n50"),
        ("CheckM completeness", "checkm_completeness"),
        ("CheckM contamination", "checkm_contamination"),
        ("Quarantined", "quarantined"), ("Selected", "selected"),
    ], notes="Every candidate type genome, ranked. CheckM values are NCBI's (CheckM v1), not "
             "recomputed here. The MIMAG admission gate is >=90% complete and <=5% "
             "contamination, evaluated on the values present.")

    sheet(wb, "Quarantine", _rd("tables/qc_contaminated_genomes.csv"), [
        ("Assembly", "accession"), ("Lowest copy identity to family", "min_copy_family_id"),
        ("Action", "action"),
    ], notes=f"A genome carrying any 16S copy below the {FAMILY_BOUNDARY}% family boundary is "
             f"quarantined whole, because a contaminant's intact copy would otherwise be preferred "
             f"over the target's fragmented one. The code then falls back down the tier ladder.")

    sheet(wb, "Synonyms", _rd("tables/synonyms.csv"), [
        ("Synonym LPSN id", "syn_lpsn_id"), ("Synonym name", "syn_name"),
        ("Kind", "syn_status_kind"), ("Correct LPSN id", "correct_lpsn_id"),
        ("Correct name", "correct_name"), ("Relation", "relation"), ("Hops", "hops"),
        ("Shared type strains", "shared_type_strains"),
    ], notes="Homotypic versus heterotypic is derived by intersecting type-strain designations "
             "between a synonym record and its correct name.")

    sheet(wb, "Operons", _rd("tables/operons.csv"), [
        ("Assembly", "accession"), ("Locus", "locus"), ("LPSN id", "lpsn_id"), ("Name", "name"),
        ("Contig", "contig"), ("Start", "start"), ("End", "end"), ("Strand", "strand"),
        ("Length (nt)", "length"), ("Ambiguous bases", "n_ambiguous"),
        ("Partial", "is_partial"), ("Extraction method", "extraction_method"),
        ("Ribovore class", "ribovore_class"), ("Ribovore pass", "ribovore_pass"),
        ("sha256", "sha256"),
    ], notes="Every 16S operon copy extracted from every staged type genome. PGAP is primary; "
             "barrnap is the fallback for genomes PGAP did not annotate.")

    sheet(wb, "Counts", _rd("tables/database_universe_counts.csv"), [
        ("Metric", "metric"), ("Count", "count"), ("Definition", "definition"),
    ], notes="The build's own accounting. Every value is recomputed by the build, not carried.")

    notes = wb.create_sheet("Notes")
    _pct_multi = f"{100 * len(_multi) / n_repr:.1f}" if n_repr else "0"
    _pct_nonident = round(100 * len(_nonident) / len(_multi)) if _multi else 0
    _mism = (f"median {st.median(_spreads):g} mismatches, maximum {max(_spreads)}"
             if _spreads else "no non-identical copies")
    _ex = (f"{_extreme['name']} is the extreme ({_extreme['n_copies']} copies differing by up to "
           f"{_extreme['intragenomic_spread']} nt) and is"
           if _extreme and _extreme["intragenomic_spread"] not in ("", "0")
           else "The most divergent record is")
    _cmed = f"{st.median(_gen):.2f}" if _gen else "-"
    _cmean = f"{st.mean(_gen):.2f}" if _gen else "-"
    _cabove = sum(1 for g in _gen if g >= SPECIES_BOUNDARY)
    _note_lines = [
        f"LactoTypeDB {snapshot.BUILD_ID} - the whole database as one workbook.",
        "",
        f"Generated by src/supplement.py from {OUT}/.",
        "Every sheet renders a deposited table, and every figure in these notes is recomputed from",
        "those tables at build time.",
        "",
        "Sheets:",
        f"  Species        all {n_codes} LPSN codes in scope, with full 16S provenance. The {n_abst}",
        "                 abstentions are deposited as rows carrying their reason.",
        "  Type genomes   every candidate assembly, ranked, with CheckM values and the",
        "                 MIMAG verdict.",
        "  Quarantine     genomes excluded for 16S contamination.",
        "  Synonyms       nomenclatural resolution, homotypic and heterotypic.",
        "  Operons        every 16S copy extracted from every staged genome.",
        "  Counts         the build's own universe accounting.",
        "",
        f"Distinct sequences and names. The {n_repr} represented codes carry {distinct_16s} distinct",
        f"full-length 16S sequences across {distinct_binomial} distinct species binomials. Some names",
        "share an identical sequence (below), and some species contribute more than one subspecies.",
        "",
        f"{len(_ident_pairs)} species pairs have byte-identical full-length 16S, so no 16S region",
        "separates them:",
    ] + [f"  {p}" for p in _ident_pairs] + [
        "",
        f"Intragenomic 16S divergence. {len(_multi)} of {n_repr} records ({_pct_multi}%) come from a",
        f"genome carrying more than one rrn copy, and {len(_nonident)} of those ({_pct_nonident}%) have",
        f"copies that differ, by {_mism}. For those records a single deposited sequence is an",
        "approximation. The per-record figures are the Species-sheet n_copies and intragenomic_spread",
        f"columns. {_ex} deposited with its spread recorded. Its genome is clean by every gate applied.",
        "",
        "Type-strain 16S concordance (Species sheet column). Percent identity between each",
        "deposited 16S and the LPSN 16S accession for the same type strain, by global alignment",
        "with terminal gaps excluded (EzBioCloud / Kim 2014 convention; internal gaps count as",
        f"differences, so an indel lowers the value). Across {len(_gen)} genome-derived records: median",
        f"{_cmed}%, mean {_cmean}%, and {_cabove} at or above the {SPECIES_BOUNDARY}% species boundary. The",
        "values are deposited per record. No record was removed or substituted on this basis. The",
        f"full table is {CONCORDANCE_CSV}.",
        "",
        "Lactobacillus rhamnosus is a deviation recorded here rather than a build defect. LPSN rules",
        "it the correct name under the 2025 LoRN clinical-stability override, with",
        "Lacticaseibacillus rhamnosus the synonym.",
    ]
    for i, line in enumerate(_note_lines, 1):
        notes.cell(i, 1, line)
    notes.column_dimensions["A"].width = 96

    os.makedirs(OUT, exist_ok=True)
    _save_deterministic(wb, XLSX)
    print(f"  {os.path.relpath(XLSX)}")
    for ws in wb.worksheets:
        print(f"      {ws.title:<16} {ws.max_row - (3 if ws.title != 'Notes' else 0):>6} rows"
              f"  x {ws.max_column} cols")
    return True


def main():
    compute_concordance()
    build_workbook()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
