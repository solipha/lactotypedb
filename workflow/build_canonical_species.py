#!/usr/bin/env python3
"""The species ground truth every classifier is scored against, defined once.

Why this exists. Two label sources exist and they carry different quantities.

  - the reference FASTA header (">GCF_x<TAB>Genus species") carries the source record's organism
    name, which is a provenance fact about where the sequence came from
  - database_universe_accounting.csv:species_binomial carries the curated binomial

They agree for 458 of 460 entries once the subspecies rank is collapsed. 35 entries differ by
"subsp. x" alone, which is a matter of rank granularity. Two differ in genus because the source
record predates Zheng 2020: D16549.1 (Lactobacillus casei) and KY242444.3 (Lactobacillus futsaii).
Neither is an error. Each is the other kind of label.

The comparison needs one truth. dada2::assignSpecies parses Genus/Species from the reference file
it is handed, so its labels cannot be re-mapped afterwards. A derived reference is built for it and
the deposited file is left unpatched. Unassigner keys its output on the accession (typestrain_id)
and re-maps at scoring time. IDTAXA builds its taxonomy from this map. Scoring three methods
against three label sets would compare the label sets, which is the reasoning behind the
same-reference-by-sha guard applied to labels.

Two rules, each defined once here.

  1. Subspecies collapse. The canonical basis is 434 species, so "X subsp. y" -> "X". The
     conspecifics need it, their labels carrying subsp. on 19 of 215 distinct names.
  2. The curated rename. This is a deliberate deviation from LPSN, recorded as such rather than as
     a correction. Read this before touching it, because the obvious reading is backwards.

     LPSN, the authoritative nomenclature, rules that *Lacticaseibacillus rhamnosus* is the synonym
     and *Lactobacillus rhamnosus* is the correct name. That is the 2025 LoRN clinical-stability
     override, and it points the opposite way from every comparable case (LPSN: 'Lactobacillus
     casei' -> 'Lacticaseibacillus casei'; 'Lactobacillus futsaii' -> 'Companilactobacillus
     futsaii'). Verified in outputs/v1.0.0/tables/synonyms.csv, which is what accounting.py's
     genus_fix_map reads.

     Consequences:
       - the deposited database's species_binomial = "Lactobacillus rhamnosus" is the current
         name, and its stale_genus_name = FALSE is correct.
       - the reference build applies the LoRN override, so it and LPSN agree on
         *Lactobacillus rhamnosus*. This tree differs by design.

     The reason for differing is that the genomics disagree with the name. A
     leave-one-species-out test placed 338/339 rhamnosus conspecifics in *Lacticaseibacillus*.
     LPSN's ruling is nomenclatural, resting on clinical stability, and the placement is
     phylogenetic (Zheng 2020). Each holds in its own frame. This work scores against the
     phylogenetic frame, for one species, by design.

     The rename substitutes a name LPSN calls a synonym. It affects 1 of 434 species. Every
     published number derived from it states the deviation, described as a deviation rather than
     as a correction, and without implying the database is wrong.

Both rules are needed in two places, the 460-entry reference and the 10,329 conspecifics, where 339
sequences carry the LPSN-correct rhamnosus label. That is how one constant becomes two copies that
drift, so they are defined once here and imported. The rename is keyed by name, because a
nomenclatural claim is a claim about a name. canonical_labels() then verifies every normalised
label lands inside the 434, so a rename applying to nothing goes to FAIL.
"""
from __future__ import annotations

import csv
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REF = os.path.join(ROOT, "outputs", "classifier", "db", "unassigner_species.fasta")
ACC = os.path.join(ROOT, "outputs", "v1.0.0", "tables", "database_universe_accounting.csv")
CONSPEC = os.path.join(ROOT, "outputs", "classifier", "validation", "family_conspecifics.fasta")
OUT = os.path.join(ROOT, "outputs", "classifier", "canonical_species.tsv")
# Emitted so non-Python consumers (the R scorers) LOOK UP the rules instead of reimplementing them.
# The R side needed the same subsp.-collapse and rename to score the conspecifics; writing those
# rules again in R would be a second definition in a second language, the exact thing
# this module exists to prevent. R reads this table and applies no rules of its own.
OUT_LABELS = os.path.join(ROOT, "outputs", "classifier", "canonical_label_map.tsv")

_SUBSP = re.compile(r"\s+subsp\..*$")

# Rule 2: the curated renames, defined once, keyed by name.
# A deviation rather than a correction. LPSN rules "Lactobacillus rhamnosus" correct and "Lacticaseibacillus rhamnosus"
# a SYNONYM (the 2025 LoRN clinical-stability override). This deliberately overrides LPSN for one
# species, on genomic grounds (338/339 conspecifics place in Lacticaseibacillus). See the module
# docstring. Disclose it wherever a derived number is published.
CURATED_RENAME = {
    "Lactobacillus rhamnosus": "Lacticaseibacillus rhamnosus",
}

# The canonical basis, asserted so a silent shift in any input goes to FAIL rather than through.
EXPECT_ENTRIES, EXPECT_SPECIES, EXPECT_GENERA = 460, 434, 37


def normalise(label: str) -> str:
    """Any species label -> its canonical binomial. Rule 1 then rule 2."""
    sp = _SUBSP.sub("", label.strip())
    return CURATED_RENAME.get(sp, sp)


def _headers(fp):
    for line in open(fp):
        if line.startswith(">"):
            p = line[1:].rstrip("\n").split(None, 1)
            yield p[0], (p[1].strip() if len(p) > 1 else "")


def canonical_labels():
    """accession -> canonical species, for the reference's entries."""
    accs = [a for a, _ in _headers(REF)]
    table = {r["accession"]: r["species_binomial"]
             for r in csv.DictReader(open(ACC)) if r.get("accession")}
    missing = [a for a in accs if a not in table]
    if missing:
        sys.exit(f"FAIL: {len(missing)} reference accessions absent from the accounting table: "
                 f"{missing[:5]} - the ground truth would silently omit them")
    return {a: normalise(table[a]) for a in sorted(accs)}


def main():
    rows = sorted(canonical_labels().items())
    species = {sp for _, sp in rows}
    genera = {sp.split()[0] for _, sp in rows}

    print(f"  reference entries : {len(rows)}")
    print(f"  distinct species  : {len(species)}")
    print(f"  distinct genera   : {len(genera)}")

    bad = []
    if len(rows) != EXPECT_ENTRIES:
        bad.append(f"entries {len(rows)} != {EXPECT_ENTRIES}")
    if len(species) != EXPECT_SPECIES:
        bad.append(f"species {len(species)} != {EXPECT_SPECIES}")
    if len(genera) != EXPECT_GENERA:
        bad.append(f"genera {len(genera)} != {EXPECT_GENERA}")

    # Every curated rename must actually fire, and land somewhere real.
    fired = {k: 0 for k in CURATED_RENAME}
    table = {r["accession"]: r["species_binomial"]
             for r in csv.DictReader(open(ACC)) if r.get("accession")}
    for a, _ in rows:
        raw = _SUBSP.sub("", table[a])
        if raw in fired:
            fired[raw] += 1
    for k, n in fired.items():
        print(f"  curated rename    : {k!r} -> {CURATED_RENAME[k]!r}  fired on {n} reference entry(ies)")
        if n == 0:
            bad.append(f"curated rename {k!r} fired on NOTHING - a rule that does nothing is a lie")

    # The conspecifics carry their own labels and are scored on the false-novelty axis. Every one of
    # them must normalise INTO the 434, or that axis is scored against names the reference lacks.
    if os.path.exists(CONSPEC):
        clabels = {lab for _, lab in _headers(CONSPEC) if lab}
        stray = sorted({lab for lab in clabels if normalise(lab) not in species})
        print(f"  conspecific labels: {len(clabels)} distinct; "
              f"{len(stray)} do NOT normalise into the canonical {len(species)}")
        for s in stray[:10]:
            print(f"    STRAY {s!r} -> {normalise(s)!r}")
        if stray:
            bad.append(f"{len(stray)} conspecific label(s) fall outside the canonical basis")

    if bad:
        sys.exit("FAIL: " + "; ".join(bad))

    with open(OUT, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "species_binomial"])
        w.writerows(rows)
    print(f"  wrote {OUT}")

    # raw label -> canonical, for every label any query set carries. R looks this up.
    raw = set()
    for fp in (REF, CONSPEC):
        if os.path.exists(fp):
            raw.update(lab for _, lab in _headers(fp) if lab)
    with open(OUT_LABELS, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["raw_label", "species_binomial"])
        w.writerows(sorted((r, normalise(r)) for r in raw))
    print(f"  wrote {OUT_LABELS}  ({len(raw)} distinct raw labels)")
    print(f"  PASS: one ground truth, {EXPECT_ENTRIES} entries / {EXPECT_SPECIES} species / "
          f"{EXPECT_GENERA} genera; every conspecific label lands inside it.")


if __name__ == "__main__":
    main()
