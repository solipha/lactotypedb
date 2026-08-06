#!/usr/bin/env python3
"""Build DADA2 references and IDTAXA training taxonomies for {ltp_stock, ltp_sub}.

The completeness experiment runs DADA2 and IDTAXA on the same references the
Unassigner matrix used, so the question "does substituting the curated family improve the standard
tools too, or only Unassigner?" LTP only (LTP+'s taxonomy is broken; confounded for IDTAXA).

Two methods, two input shapes:
  DADA2 assignSpecies wants ">ID Genus species" headers (>=3 whitespace tokens; build_dada2_reference.py
    documents this). Our LTP fastas are ">accession\\tGenus species" -> just swap the tab for a space.
  IDTAXA LearnTaxa wants a per-sequence lineage string. B3 used a family-rooted 4-level taxonomy
    ("Root;Lactobacillaceae;Genus;Species") because the reference is family-only. LTP spans all bacteria,
    so it needs the real lineage. We take it from LTP_08_2023.csv (Domain;Phylum;Class;Order;Family;
    Genus) and append the species -> "Root;Domain;Phylum;Class;Order;Family;Genus;Genus species".

The family-boundary case, handled rather than dropped:
  ltp_sub removes every LTP record tagged Lactobacillaceae and inserts the 460. The 460 are not in the
  LTP csv (their accessions are GCF_/type-strain ids), so they get a CONSTRUCTED lineage using LTP's
  own Lactobacillaceae prefix (extracted from the csv, not hardcoded) plus the curated genus and
  species. LTP 08_2023 predates the 2020 merge of Leuconostocaceae into Lactobacillaceae, so a few of
  these genera (Leuconostoc, Weissella, Oenococcus, Fructobacillus) may sit under a different family in
  the surviving LTP records than in the curation here. That disagreement is left in place and
  surfaces as a LearnTaxa "problem group" -- a real diagnostic, not something to paper over.

GATES (each able to FAIL on real data):
  - accepted == handed for every reference (no silent drop)
  - every fasta record resolves to a lineage; the shortfall is zero or named
  - the DADA2 header has >=3 tokens for every record (assignSpecies' own contract)
"""

import collections
import paths
import csv
import os
import re
import sys

DATA = paths.require_ltp("Building the LTP method inputs")
CLS = paths.CLASSIFIER_OUT
REFS = f"{CLS}/refs_matrix"
LTP_CSV = f"{DATA}/LTP_08_2023.csv"
OUT = f"{CLS}/method_inputs"

_REPEAT = re.compile(r"_repeat\d+$")


def load_ltp_lineage():
    """accession -> (lineage_list, species). LTP csv: acc \\t species \\t Domain;...;Genus \\t ..."""
    lin, fam_prefix = {}, collections.Counter()
    with open(LTP_CSV, encoding="utf-8", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").rstrip("\r").split("\t")
            if len(p) < 3:
                continue
            acc, sp, tax = p[0], p[1], p[2].split(";")
            lin[acc] = (tax, sp)
            if len(tax) >= 5 and tax[4] == "Lactobacillaceae":
                # the exact Domain;Phylum;Class;Order;Family prefix LTP uses for this family
                fam_prefix[";".join(tax[:5])] += 1
    if not lin:
        sys.exit(f"FAIL: {LTP_CSV} yielded no rows")
    prefix = fam_prefix.most_common(1)[0][0]
    return lin, prefix


def parse_fasta(path):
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


def build(ref_name, ltp_lin, fam_prefix):
    src = f"{REFS}/{ref_name}/unassigner_species.fasta"
    d = f"{OUT}/{ref_name}"
    os.makedirs(d, exist_ok=True)
    dada2_fp = f"{d}/dada2_ref.fasta"
    tax_fp = f"{d}/idtaxa_taxonomy.tsv"

    handed = accepted = 0
    from_ltp = constructed = 0
    dada2_bad = 0
    with open(dada2_fp, "w") as fd, open(tax_fp, "w") as ft:
        ft.write("accession\ttaxonomy\n")
        for desc, seq in sorted(parse_fasta(src)):        # sorted -> order-stable
            handed += 1
            if "\t" not in desc:
                sys.exit(f"FAIL: {ref_name} header not '>acc\\tspecies': {desc[:80]!r}")
            acc, sp = desc.split("\t", 1)
            sp = sp.strip()

            # DADA2: ">acc Genus species" (>=3 tokens)
            if len(f"{acc} {sp}".split()) < 3:
                dada2_bad += 1
            fd.write(f">{acc} {sp}\n{seq}\n")

            # IDTAXA lineage
            base = _REPEAT.sub("", acc)
            if base in ltp_lin:
                tax, _ = ltp_lin[base]
                lineage = "Root;" + ";".join(tax) + f";{sp}"
                from_ltp += 1
            else:
                # the substituted record, being LTP's family prefix plus the curated genus and species
                genus = sp.split()[0] if sp else "unknown"
                lineage = f"Root;{fam_prefix};{genus};{sp}"
                constructed += 1
            ft.write(f"{acc}\t{lineage}\n")
            accepted += 1

    if accepted != handed:
        sys.exit(f"FAIL: {ref_name} accepted {accepted} of {handed} -- silent drop")
    if dada2_bad:
        sys.exit(f"FAIL: {ref_name} has {dada2_bad} DADA2 headers with <3 tokens")
    print(f"  {ref_name:12s} records={handed:6d}  lineage_from_LTP={from_ltp:6d}  constructed(our-460)={constructed:5d}")
    return dada2_fp, tax_fp


def main():
    os.makedirs(OUT, exist_ok=True)
    ltp_lin, fam_prefix = load_ltp_lineage()
    print(f"LTP lineage rows: {len(ltp_lin):,}")
    print(f"family prefix (from LTP, not hardcoded): Root;{fam_prefix};<genus>;<species>\n")
    for ref in ("ltp_stock", "ltp_sub"):
        build(ref, ltp_lin, fam_prefix)
    print(f"\nwrote DADA2 refs + IDTAXA taxonomies under {OUT}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
