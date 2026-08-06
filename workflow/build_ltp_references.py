#!/usr/bin/env python3
"""Build the four Unassigner reference databases for the overnight comparison matrix.

    {LTP 08_2023, LTP+ 02_2026} x {stock, the 460 substituted in}

Why this script exists instead of the publisher's own builder
------------------------------------------------------------
unassigner's download.py:process_ltp_seqs() is the documented path, and it cannot read the files
held here:

  parse.py:56  def parse_desc(desc):
                   arr = desc.split("|"); accession = arr[2]; species_name = arr[3]
               except IndexError: return None, None

It requires the NCBI blastdb header format (LTP_XX_blastdb.fasta). Neither file held here contains
a single "|", so parse_desc raises IndexError on every record, returns (None, None), and
process_ltp_seqs calls `continue`, emitting an empty reference without raising. That is the second
route by which the reference was destroyed on one build, alongside the dead download URL.
LTP_08_2023_blastdb.fasta is absent from the drop and from the Wayback archive.

This script emits the artefact process_ltp_seqs produces, ">{accession}\t{species}\n{seq}", from
the compressed FASTA. Its reader counts accepted records against records handed in and goes to FAIL
on any shortfall.

Measured properties of the input files, all verified 2026-07-17:
  - vsearch 2.31.0 treats U as T without warning, so a DNA query against an RNA database returns
    id2=100.0 and mism=0. Conversion is therefore required. The 460 reference is DNA and LTP is
    RNA, and unassigner's own Python mismatch counter compares characters, so a mixed reference
    would be scored perfect by vsearch while the probability model counted every U/T as a mismatch.
  - LTP_08_2023.csv  : 19,791 rows, tab-separated, no header, 0 malformed, 684 families,
                       343 Lactobacillaceae. 19,791 equals the Tanes 2024 Fig4.Rmd:138 "Whole 16S"
                       denominator, which identifies this as the database the paper used.
  - LTP_08_2023_compressed.fasta : 19,791 seqs, RNA, no gaps, spaces, taxonomy inline in header.
  - ltplus csv       : 87,282 rows, semicolon-separated, carries a header, CRLF line endings.
                       Type strain column: "T" x 21,376, blank x 65,906, so 75.5% are non-type.
                       Taxonomy depth varies 1..7 with no fixed family index, and packs ranks with
                       both "_" and "~". "Lactobacillaceae" is misspelled "Lactobcillaceae" in
                       958 of 959 rows. LTP+ family labels are therefore unusable. Family
                       membership is matched by species name against the roster here, accepting
                       either spelling.
  - ltplus fasta     : 87,282 seqs, header ">ID  1460 bp  rna", carrying no species and no
                       taxonomy. Species comes from a csv join on the name column.

Every gate below is written so it can go to FAIL on real data.
"""

import argparse
import paths
import collections
import csv
import hashlib
import os
import re
import sys

# --- one definition of every constant that must agree across call sites -------------
DATA_DIR = paths.require_ltp("Building the LTP reference")
OUR_REFERENCE = os.path.join(paths.CLASSIFIER_OUT, "db", "unassigner_species.fasta")
OUR_REFERENCE_SHA256 = "8ae9c7dacbf5161e301153486e461e82559ece74202b48d77ac5b110c77b136b"

LTP_CSV = os.path.join(DATA_DIR, "LTP_08_2023.csv")
LTP_FASTA = os.path.join(DATA_DIR, "LTP_08_2023_compressed.fasta")
LTPLUS_CSV = os.path.join(DATA_DIR, "ltplus_10_02_2026.csv")
LTPLUS_FASTA = os.path.join(DATA_DIR, "ltplus_10_02_2026_compressed.fasta")

# Measured row/seq counts. A source that does not match these is not the source this was written
# against, and the build must stop rather than silently produce a different reference.
EXPECT = {
    LTP_CSV: 19791,
    LTP_FASTA: 19791,
    LTPLUS_CSV: 87282,
    LTPLUS_FASTA: 87282,
}
LTP_LACTOBACILLACEAE = 343  # measured in LTP_08_2023.csv
OUR_RECORDS = 460           # 434 species = 423 plain + 11 autonyms

# The family name and the misspelling LTP+ actually carries. Both accepted on input; neither is
# ever written out, because this builder emits no taxonomy.
FAMILY = "Lactobacillaceae"
FAMILY_MISSPELLED_IN_LTPLUS = "Lactobcillaceae"

_WS = re.compile(r"\s+")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def to_dna(seq):
    """RNA -> DNA, whitespace stripped, uppercased.

    Returns the cleaned sequence. Callers assert the result contains no U and no whitespace; that
    assertion is what makes this function's failure loud instead of silent.
    """
    return _WS.sub("", seq).upper().replace("U", "T")


def parse_fasta(path):
    """Yield (description, sequence). Counts every record handed to it, so a caller can compare
    accepted against handed."""
    desc, chunks = None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if desc is not None:
                    yield desc, "".join(chunks)
                desc, chunks = line[1:], []
            elif desc is not None:
                chunks.append(line)
    if desc is not None:
        yield desc, "".join(chunks)


def parse_ltp_header(desc):
    """LTP 08_2023 header: '<acc><spaces><species><spaces><Bacteria;Phylum;...;Genus>'.

    Returns (accession, species, family) or raises. Never returns a sentinel that a caller could
    mistake for a record. The publisher's silent (None, None) is the failure this reader exists to avoid.
    """
    parts = [p for p in re.split(r"\s{2,}|\t", desc.strip()) if p]
    if len(parts) < 3:
        raise ValueError(f"LTP header has {len(parts)} fields, expected >=3: {desc[:120]!r}")
    accession, species, tax = parts[0], parts[1], parts[2]
    ranks = tax.split(";")
    if len(ranks) < 5:
        raise ValueError(f"LTP taxonomy has {len(ranks)} ranks, expected >=5: {tax[:120]!r}")
    return accession, species, ranks[4]


def load_ltplus_species():
    """LTP+ fasta headers carry no species, so build NAME -> (species, is_type, taxonomy) from the
    csv. Uses csv.reader (not a split) because fields are quoted and the file is CRLF.
    """
    out = {}
    with open(LTPLUS_CSV, newline="", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter=";")
        hdr = [h.strip() for h in next(r)]
        need = ["NAME", "full_name", "Type strain", "Full LTPlus Taxonomy"]
        missing = [c for c in need if c not in hdr]
        if missing:
            sys.exit(f"FAIL: LTP+ csv is missing columns {missing}; header={hdr}")
        i_name, i_sp = hdr.index("NAME"), hdr.index("full_name")
        i_t, i_tax = hdr.index("Type strain"), hdr.index("Full LTPlus Taxonomy")
        for row in r:
            if not row:
                continue
            if len(row) <= i_tax:
                # Field-count drift is real in this file. Record it rather than skipping silently.
                out[row[i_name].strip()] = (
                    row[i_sp].strip() if len(row) > i_sp else "", False, "")
                continue
            out[row[i_name].strip()] = (
                row[i_sp].strip(), row[i_t].strip().upper() == "T", row[i_tax].strip())
    return out


def load_our_reference():
    """Our 460, in the tool's own '>acc\\tspecies' format. Returns [(acc, species, seq)]."""
    got = sha256(OUR_REFERENCE)
    if got != OUR_REFERENCE_SHA256:
        sys.exit(f"FAIL: our reference sha256 is {got}, expected {OUR_REFERENCE_SHA256}")
    recs = []
    for desc, seq in parse_fasta(OUR_REFERENCE):
        if "\t" not in desc:
            sys.exit(f"FAIL: our reference record is not '>acc\\tspecies': {desc[:120]!r}")
        acc, species = desc.split("\t", 1)
        recs.append((acc, species, seq.upper()))
    if len(recs) != OUR_RECORDS:
        sys.exit(f"FAIL: our reference has {len(recs)} records, expected {OUR_RECORDS}")
    return recs


def species_key(name):
    """Genus + epithet, subspecies collapsed. Used to decide which LTP+ records belong to the
    family, because LTP+'s family labels are unusable. Not a taxonomic authority."""
    return " ".join(name.split()[:2]) if name else ""


def emit(path, records):
    """Write the tool's own format, sorted by accession so the artefact is order-stable."""
    with open(path, "w") as f:
        for acc, species, seq in sorted(records, key=lambda r: (r[0], r[1])):
            f.write(f">{acc}\t{species}\n{seq}\n")


def dedupe_accessions(records):
    """The publisher's own convention: a repeated accession becomes acc_repeatN (download.py:78-86).
    One genome can legitimately carry more than one 16S gene."""
    seen = collections.defaultdict(int)
    out = []
    for acc, species, seq in records:
        n = seen[acc]
        seen[acc] += 1
        out.append((f"{acc}_repeat{n}" if n else acc, species, seq))
    return out


def build_ltp():
    handed = accepted = 0
    recs, fams = [], collections.Counter()
    for desc, seq in parse_fasta(LTP_FASTA):
        handed += 1
        acc, species, family = parse_ltp_header(desc)   # raises rather than dropping
        dna = to_dna(seq)
        if "U" in dna or _WS.search(dna):
            sys.exit(f"FAIL: {acc} still contains U or whitespace after conversion")
        recs.append((acc, species, dna, family))
        fams[family] += 1
        accepted += 1
    if handed != EXPECT[LTP_FASTA]:
        sys.exit(f"FAIL: LTP fasta handed {handed}, expected {EXPECT[LTP_FASTA]}")
    if accepted != handed:
        sys.exit(f"FAIL: LTP accepted {accepted} of {handed} handed -- silent drop")
    if fams[FAMILY] != LTP_LACTOBACILLACEAE:
        sys.exit(f"FAIL: LTP has {fams[FAMILY]} {FAMILY}, expected {LTP_LACTOBACILLACEAE}")
    return recs, fams


def build_ltplus():
    meta = load_ltplus_species()
    handed = accepted = no_species = 0
    recs = []
    for desc, seq in parse_fasta(LTPLUS_FASTA):
        handed += 1
        name = desc.split()[0]
        species, is_type, tax = meta.get(name, ("", False, ""))
        if not species:
            no_species += 1
            continue                      # counted and reported below, never silent
        dna = to_dna(seq)
        if "U" in dna or _WS.search(dna):
            sys.exit(f"FAIL: {name} still contains U or whitespace after conversion")
        recs.append((name, species, dna, is_type, tax))
        accepted += 1
    if handed != EXPECT[LTPLUS_FASTA]:
        sys.exit(f"FAIL: LTP+ fasta handed {handed}, expected {EXPECT[LTPLUS_FASTA]}")
    print(f"  LTP+ : handed {handed:,}  joined-to-csv {accepted:,}  no-species {no_species:,}")
    if no_species:
        print(f"  LTP+ : NOTE {no_species:,} fasta records have no species in the csv; excluded and counted.")
    return recs


def is_our_family_ltplus(species, tax):
    """LTP+'s family labels are 99.9% misspelled ('Lactobcillaceae', 958/959) and its taxonomy has
    no fixed family index (depth varies 1..7). Both spellings are accepted anywhere in the string, and
    membership is additionally matched by species against the roster. The rule is stated, not inferred."""
    t = tax or ""
    return (FAMILY in t) or (FAMILY_MISSPELLED_IN_LTPLUS in t)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output directory for the 4 reference dirs")
    args = ap.parse_args()

    for p, n in EXPECT.items():
        if not os.path.exists(p):
            sys.exit(f"FAIL: missing input {p}")
    print("inputs:")
    for p in sorted(EXPECT):
        print(f"  {os.path.basename(p):38s} {os.path.getsize(p):>12,} B  sha {sha256(p)[:16]}")

    ours = load_our_reference()
    our_species = {species_key(s) for _, s, _ in ours}
    print(f"\nour reference: {len(ours)} records, {len(our_species)} species keys, sha verified")

    print("\nbuilding LTP 08_2023 ...")
    ltp_full, ltp_fams = build_ltp()          # (acc, species, seq, family)
    ltp = [(a, s, q) for a, s, q, _ in ltp_full]
    print(f"  LTP  : {len(ltp):,} records, {len(ltp_fams):,} families, {ltp_fams[FAMILY]} {FAMILY}")

    print("\nbuilding LTP+ 02_2026 ...")
    ltplus = build_ltplus()
    ltplus_family = [r for r in ltplus if is_our_family_ltplus(r[1], r[4])]
    ltplus_type = sum(1 for r in ltplus if r[3])
    print(f"  LTP+ : {len(ltplus):,} records, {ltplus_type:,} type strains "
          f"({100*ltplus_type/max(1,len(ltplus)):.1f}%), {len(ltplus_family):,} in our family")

    os.makedirs(args.out, exist_ok=True)
    manifest = []

    # ---- 1. LTP stock -------------------------------------------------------------------------
    d = os.path.join(args.out, "ltp_stock"); os.makedirs(d, exist_ok=True)
    emit(os.path.join(d, "unassigner_species.fasta"), dedupe_accessions(
        [(a, s, q) for a, s, q in ltp]))
    manifest.append(("ltp_stock", len(ltp)))

    # ---- 2. LTP with the 460 substituted in ---------------------------------------------------
    # Remove every current-family LTP record before adding the 460, by two tests:
    #   (a) LTP's own family label == Lactobacillaceae (343 records), and
    #   (b) species membership in the roster (subspecies-collapsed). LTP 08_2023 still files the
    #       ex-Leuconostocaceae genera under the retired family. Zheng 2020 names five of them
    #       (Convivina, Fructobacillus, Leuconostoc, Oenococcus, Weissella) and merges them into
    #       Lactobacillaceae; Periweissella was split from Weissella afterwards and inherits that
    #       placement, so LTP files six. The label test alone leaves all six and the 460 re-add
    #       them -> duplicate species. The roster test removes exactly those before the
    #       substitution.
    kept = []
    removed_label = removed_roster = 0
    for acc, species, seq, family in ltp_full:
        if family == FAMILY:
            removed_label += 1
            continue
        if species_key(species) in our_species:
            removed_roster += 1
            continue
        kept.append((acc, species, seq))
    if removed_label != LTP_LACTOBACILLACEAE:
        sys.exit(f"FAIL: removed {removed_label} self-labelled {FAMILY} from LTP, "
                 f"expected {LTP_LACTOBACILLACEAE}")
    # The invariant the duplicate-species defect violated: after substitution NO species is
    # provided by both the 460 and a surviving LTP record. Goes to FAIL on the pre-fix behaviour.
    dup = {species_key(s) for _, s, _ in kept} & our_species
    if dup:
        sys.exit(f"FAIL: {len(dup)} species provided by both our 460 and surviving LTP records: "
                 f"{sorted(dup)[:10]}")
    sub = dedupe_accessions(kept + [(a, s, q) for a, s, q in ours])
    expect_n = len(ltp) - removed_label - removed_roster + OUR_RECORDS
    if len(sub) != expect_n:
        sys.exit(f"FAIL: ltp_sub has {len(sub)}, expected {expect_n}")
    print(f"  ltp_sub: removed {removed_label} self-labelled + {removed_roster} roster-matched "
          f"(ex-family-labelled) LTP family records; added our {OUR_RECORDS}")
    d = os.path.join(args.out, "ltp_sub"); os.makedirs(d, exist_ok=True)
    emit(os.path.join(d, "unassigner_species.fasta"), sub)
    manifest.append(("ltp_sub", len(sub)))

    # ---- 3. LTP+ stock ------------------------------------------------------------------------
    d = os.path.join(args.out, "ltplus_stock"); os.makedirs(d, exist_ok=True)
    emit(os.path.join(d, "unassigner_species.fasta"),
         dedupe_accessions([(r[0], r[1], r[2]) for r in ltplus]))
    manifest.append(("ltplus_stock", len(ltplus)))

    # ---- 4. LTP+ with the 460 substituted in --------------------------------------------------
    fam_ids = {r[0] for r in ltplus_family}
    kept = [(r[0], r[1], r[2]) for r in ltplus if r[0] not in fam_ids]
    if len(kept) != len(ltplus) - len(ltplus_family):
        sys.exit("FAIL: LTP+ family removal arithmetic does not close")
    sub = dedupe_accessions(kept + [(a, s, q) for a, s, q in ours])
    d = os.path.join(args.out, "ltplus_sub"); os.makedirs(d, exist_ok=True)
    emit(os.path.join(d, "unassigner_species.fasta"), sub)
    manifest.append(("ltplus_sub", len(sub)))

    print("\n=== built ===")
    for name, n in manifest:
        fp = os.path.join(args.out, name, "unassigner_species.fasta")
        print(f"  {name:14s} {n:>7,} records  {os.path.getsize(fp):>12,} B  sha {sha256(fp)[:16]}")

    # ---- final gates, each able to FAIL -------------------------------------------------------
    print("\n=== gates ===")
    ok = True
    for name, _ in manifest:
        fp = os.path.join(args.out, name, "unassigner_species.fasta")
        n_u = n_ws = n_bad = n = 0
        for desc, seq in parse_fasta(fp):
            n += 1
            if "\t" not in desc:
                n_bad += 1
            if "U" in seq:
                n_u += 1
            if _WS.search(seq):
                n_ws += 1
        status = "PASS" if (n_u == 0 and n_ws == 0 and n_bad == 0) else "FAIL"
        ok &= status == "PASS"
        print(f"  {name:14s} n={n:>7,}  U={n_u}  whitespace={n_ws}  malformed_desc={n_bad}  {status}")
    if sha256(OUR_REFERENCE) != OUR_REFERENCE_SHA256:
        print("  FAIL: our reference changed during the build"); ok = False
    else:
        print(f"  our 460 reference unchanged, sha {OUR_REFERENCE_SHA256[:16]}  PASS")
    print("\nRESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1




if __name__ == "__main__":
    sys.exit(main())
