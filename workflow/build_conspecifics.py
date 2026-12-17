#!/usr/bin/env python3
"""The 16S sequences of further genomes of described species, which step 3 screens candidates against.

    git show v1.1.0:outputs/classifier/validation/family_conspecifics.fasta  > old.fasta
    git show v1.1.0:outputs/classifier/validation/conspecific_benchmark.tsv > old.tsv
    python workflow/build_conspecifics.py old.fasta old.tsv

The set is the one of v1.1.0 (its Zenodo record is 10.5281/zenodo.23830750), selected by a search of July 2026:
every 16S copy of a genome with at least 95% ANI to a type genome. Two things change here.

Copies with an assembly error leave. An assembly can lose a stretch of the gene, repeat one, or join the gene to
that of another organism. A copy leaves where one stretch of it holds MIN_DIFFERENCES or more differences, denser
than DENSITY in 100 alignment columns, against the type-strain sequence of every species its genome is within 95%
ANI of. The differences between the 16S genes of one species lie scattered, so they do not add up to such a
stretch. conspecifics_left_out.tsv lists the copies that left.

Each sequence is named by its genome: the species of a type genome itself, else the species of the closest type
genome in genomes.csv, which is NCBI's. Where NCBI gives none at 95% ANI or above, the name of v1.1.0 stays, under
its current LPSN name. The header is ">sequence Genus species genome".
"""
import argparse
import csv
import os
import sys
from multiprocessing import Pool

import paths
from species_rank import species_rank

sys.path.insert(0, os.path.join(paths.REPO, "src"))
import emit  # noqa: E402
import lib  # noqa: E402

# Chosen on the 10,329 copies of v1.1.0. No stretch they mark occurs in a genome of the same species from another
# laboratory, so none is a variant that the species is known to carry.
DENSITY = 16
MIN_DIFFERENCES = 16
OUT = os.path.join(paths.CLASSIFIER_OUT, "validation")
FIELDS = ["sequence", "genome", "species", "length", "stretch_from", "stretch_to", "stretch_differences"]


def dense_stretch(pair):
    """(first column, last column, differences) of the stretch in which the two sequences differ at more than
    DENSITY in 100 alignment columns: the highest-scoring run under 100 - DENSITY per difference and -DENSITY per
    agreeing column. A base that a sequence leaves ambiguous is no difference."""
    flags = [x != y and ("-" in (x, y) or (x in "ACGT" and y in "ACGT")) for x, y in zip(*emit.overlap(*pair))]
    best = score = start = 0
    found = (0, 0)
    for i, d in enumerate(flags):
        if score <= 0:
            score, start = 0, i
        score += 100 - DENSITY if d else -DENSITY
        if score > best:
            best, found = score, (start, i + 1)
    return found[0] + 1, found[1], sum(flags[found[0]:found[1]])


def read(name):
    with open(os.path.join(paths.DB_OUTPUT_ROOT, name), newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", help="family_conspecifics.fasta of v1.1.0")
    ap.add_argument("table", help="conspecific_benchmark.tsv of v1.1.0")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    a = ap.parse_args()

    current = {r["syn_name"]: r["correct_name"] for r in read("tables/synonyms.csv")}
    now = lambda name: species_rank(current.get(name, name))                     # noqa: E731
    genomes = {lib.accession_core(r["accession"]): r for r in read("genomes.csv")}
    species = {r["name"]: r["species"] for r in read("type_strains.csv")}
    types = {}
    for head, s in lib.read_fasta(os.path.join(paths.DB_OUTPUT_ROOT, "lactotypedb.fasta")):
        types.setdefault(species[lib.fasta_name(head)], []).append(s.upper())

    with open(a.table, newline="") as fh:
        rows = {r["seqid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    seqs = {h.split()[0]: s.upper() for h, s in lib.read_fasta(a.fasta)}
    lib.require(set(seqs) == set(rows), "the two files do not hold the same sequences")

    name, pairs = {}, {}
    for i, r in rows.items():
        g = genomes.get(lib.accession_core(r["assembly"]), {})
        if g.get("label") == "type":
            name[i] = g["species"]
        elif g.get("closest_species") and float(g["ani"]) >= 95:
            name[i] = g["closest_species"]
        else:
            name[i] = now(r["closest_species"])
        near = {name[i]} | {now(n) for n in r["species_within_95"].split(";")}
        pairs[i] = [(seqs[i], t) for n in sorted(near) for t in types.get(n, [])]
        lib.require(pairs[i], f"{i}: no type-strain sequence of {sorted(near)}")

    todo = sorted({p for ps in pairs.values() for p in ps})
    with Pool(a.jobs) as pool:
        stretch = dict(zip(todo, pool.imap(dense_stretch, todo, chunksize=25)))
    left = []
    for i in seqs:
        found = [stretch[p] for p in pairs[i]]
        if all(n >= MIN_DIFFERENCES for _f, _t, n in found):
            left.append(dict(zip(FIELDS, [i, rows[i]["assembly"], name[i], len(seqs[i]), *min(found, key=lambda x: x[2])])))
    gone = {x["sequence"] for x in left}

    with open(os.path.join(OUT, "family_conspecifics.fasta"), "w") as fh:
        fh.writelines(f">{i} {name[i]} {rows[i]['assembly']}\n{s}\n" for i, s in seqs.items() if i not in gone)
    with open(os.path.join(OUT, "conspecifics_left_out.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(left, key=lambda x: (x["species"], x["genome"], x["sequence"])))
    print(f"{len(seqs)} sequences read, {len(gone)} of {len({x['genome'] for x in left})} genomes left out, "
          f"{len(seqs) - len(gone)} written under {len(set(name.values()))} species names")


if __name__ == "__main__":
    main()
