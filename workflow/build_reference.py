#!/usr/bin/env python
"""Build the Unassigner-format reference (unassigner_species.fasta) from
outputs/<version>/lactotypedb.fasta: one full-length type-strain 16S per type strain, 460
records across 434 species. Unassigner (Tanes 2024, s0003) requires each header to carry the species
name following the accession, whitespace-separated; process_ltp_seqs writes
'>ACCESSION\\tSpecies name'. We match that exactly.

Ingest guards, every one able to fail on real data:
  38  tolerant open-field parser: split header on '|', species = field 0, the rest
      parsed as key=value (tolerates empty method=/locus= and optional alias=).
  33  normalise CRLF on ingest.
  14  recompute the sequence length; never trust the len= column. Report disagreements.
  27  validate every accession against its format before use; print the unmatched size.
   1  assert accession uniqueness across the 460.
  3/17/18  assert the lpsn-id set equals an independently built roster
      (representatives.csv), by set equality not counts; join on lpsn_id and assert the
      name and accession agree per record. Verify the 16S bytes against the roster sha256,
      hashing the bytes rather than trusting a column, so a silently swapped sequence is caught.
"""
import csv
import hashlib
import os
import re
import sys
import collections

import paths

FASTA = os.path.join(paths.DB_OUTPUT_ROOT, "lactotypedb.fasta")
ROSTER = os.path.join(paths.DB_OUTPUT_ROOT, "tables", "representatives.csv")
OUT_DIR = os.path.join(paths.CLASSIFIER_OUT, "db")
OUT_FASTA = os.path.join(OUT_DIR, "unassigner_species.fasta")

# GCF_/GCA_ genome accessions, or INSDC/RefSeq nucleotide accessions (e.g. HM534758.1,
# OM658604.1, NR_117064.1). Validated before the sequence is used as a reference id.
ACC_RE = re.compile(r"^(?:GC[AF]_\d+\.\d+|[A-Z]{1,2}_?\d{5,9}\.\d+)$")


def parse_header(hdr):
    parts = hdr.split("|")
    species = parts[0].strip()
    fields = {}
    for p in parts[1:]:
        if "=" in p:
            k, v = p.split("=", 1)
            fields[k.strip()] = v.strip()
    return species, fields


def parse_fasta(fp):
    name, seq = None, []
    with open(fp, newline="") as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")  # a stray CR is data to strip, not a base
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            else:
                seq.append(line.strip())
        if name is not None:
            yield name, "".join(seq)


def sha256(s):
    return hashlib.sha256(s.encode()).hexdigest()


def main():
    write = "--write" in sys.argv
    os.makedirs(OUT_DIR, exist_ok=True)

    recs = []
    for hdr, seq in parse_fasta(FASTA):
        species, f = parse_header(hdr)
        recs.append({
            "species": species, "lpsn": f.get("lpsn"), "acc": f.get("acc"),
            "source": f.get("source"), "declared_len": f.get("len"),
            "raw_seq": seq, "seq": seq.upper(),
        })
    print(f"records parsed: {len(recs)}")
    by_source = collections.Counter(r["source"] for r in recs)
    print(f"sources: {dict(by_source)}")

    # recompute the length rather than trusting the declared one
    len_bad = [(r["lpsn"], r["declared_len"], len(r["raw_seq"]))
               for r in recs if r["declared_len"] and len(r["raw_seq"]) != int(r["declared_len"])]
    print(f"length disagreements (declared vs recomputed): {len(len_bad)} {len_bad[:3]}")

    # accession format, and uniqueness across the set
    acc_bad = [r["acc"] for r in recs if not ACC_RE.match(r["acc"] or "")]
    accs = [r["acc"] for r in recs]
    acc_dup = [a for a, c in collections.Counter(accs).items() if c > 1]
    print(f"bad accession format: {len(acc_bad)} {acc_bad[:5]}")
    print(f"duplicate accessions: {len(acc_dup)} {acc_dup[:5]}")

    # independent roster (representatives.csv), joined on lpsn_id
    roster = {}
    with open(ROSTER, newline="") as f:
        for row in csv.DictReader(f):
            roster[row["lpsn_id"]] = row
    fasta_lpsn = {r["lpsn"] for r in recs}
    only_fasta = fasta_lpsn - set(roster)
    only_roster = set(roster) - fasta_lpsn
    print(f"lpsn set: |fasta|={len(fasta_lpsn)} |roster|={len(roster)} "
          f"only_fasta={sorted(only_fasta)[:5]} only_roster={sorted(only_roster)[:5]}")

    name_bad, acc_join_bad, sha_bad = [], [], []
    for r in recs:
        ro = roster.get(r["lpsn"])
        if ro is None:
            continue
        if ro["name"] != r["species"]:
            name_bad.append((r["lpsn"], r["species"], ro["name"]))
        if ro["source_accession"] != r["acc"]:
            acc_join_bad.append((r["lpsn"], r["acc"], ro["source_accession"]))
        if ro.get("sha256") and sha256(r["raw_seq"]) != ro["sha256"] and sha256(r["seq"]) != ro["sha256"]:
            sha_bad.append((r["lpsn"], r["species"]))
    print(f"name disagreements vs roster: {len(name_bad)} {name_bad[:3]}")
    print(f"acc disagreements vs roster: {len(acc_join_bad)} {acc_join_bad[:3]}")
    print(f"sha256 (16S bytes) mismatches vs roster: {len(sha_bad)} {sha_bad[:3]}")

    # length distribution
    lens = sorted(len(r["seq"]) for r in recs)
    print(f"16S length: min={lens[0]} median={lens[len(lens)//2]} max={lens[-1]}")

    clean = (not len_bad and not acc_bad and not acc_dup and not only_fasta
             and not only_roster and not name_bad and not acc_join_bad and not sha_bad)
    print(f"ALL GUARDS CLEAN: {clean}")

    # No classifier-side contaminant exclusion. The database's family-coherence guard
    # (src/emit.py) already drops any out-of-family 16S from the deposited
    # fasta, so the reference is clean at source. (Historically a local CONTAMINANTS.tsv
    # excluded tujiorum's contaminated genome-16S and rogosae here; both are now absent
    # from the deposited fasta -- tujiorum repaired to MT254819.1, rogosae dropped.)

    if write:
        assert clean, "refusing to write: a guard is RED (see report above)"
        recs_sorted = sorted(recs, key=lambda r: r["species"])  # sorted, so the output is stable
        with open(OUT_FASTA, "w") as out:
            for r in recs_sorted:
                out.write(f">{r['acc']}\t{r['species']}\n{r['seq']}\n")
        print(f"WROTE {OUT_FASTA} ({len(recs_sorted)} seqs)")
    else:
        print("(report only; pass --write to emit the reference)")


if __name__ == "__main__":
    main()
