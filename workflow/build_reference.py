#!/usr/bin/env python3
"""The 16S sequences of a database release in the forms that the workflow and DADA2 read.

    python workflow/build_reference.py <release>       # a folder of outputs/

db/unassigner_species.fasta        ">accession<TAB>name", the form Unassigner reads
db/dada2_species_reference.fasta   ">accession Genus species", the form DADA2 assignSpecies reads
canonical_species.tsv              accession and species. A subspecies is given its species, under the current genus

Every sequence is that of lactotypedb.fasta, and every species that of type_strains.csv.
"""
import csv
import os
import sys

import paths

sys.path.insert(0, os.path.join(paths.REPO, "src"))
import lib  # noqa: E402


def main(release):
    root = os.path.join(paths.REPO, "outputs", release)
    with open(os.path.join(root, "type_strains.csv"), newline="") as fh:
        strains = {r["name"]: r for r in csv.DictReader(fh) if r["has_16s"] == "yes"}
    recs = []
    for head, seq in lib.read_fasta(os.path.join(root, "lactotypedb.fasta")):
        name = lib.fasta_name(head)
        accession = dict(f.split("=", 1) for f in head.split("|")[1:])["acc"]
        recs.append((name, accession, seq.upper()))
    lib.require({(n, a) for n, a, _s in recs} == {(n, r["accession_16s"]) for n, r in strains.items()},
                "lactotypedb.fasta and type_strains.csv do not hold the same sequences")
    lib.require(len({a for _n, a, _s in recs}) == len(recs), "one accession stands for two type strains")

    recs.sort(key=lambda r: r[0])
    out = paths.CLASSIFIER_OUT
    with open(os.path.join(out, "db", "unassigner_species.fasta"), "w") as fh:
        fh.writelines(f">{a}\t{n}\n{s}\n" for n, a, s in recs)
    with open(os.path.join(out, "db", "dada2_species_reference.fasta"), "w") as fh:
        fh.writelines(f">{a} {strains[n]['species']}\n{s}\n" for n, a, s in recs)
    with open(os.path.join(out, "canonical_species.tsv"), "w") as fh:
        fh.write("accession\tspecies_binomial\n")
        fh.writelines(f"{a}\t{strains[n]['species']}\n" for n, a, _s in sorted(recs, key=lambda r: r[1]))
    print(f"{len(recs)} sequences of {len({r['species'] for r in strains.values()})} species, from outputs/{release}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
