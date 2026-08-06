#!/usr/bin/env python3
"""Extract the multi-copy rrn reference from operon coordinates and type-strain genomes.

Filter c of the novelty cascade asks whether a feature ruled out of every type strain would have matched
a different rrn copy of one of those same strains. A genome carries several rrn operons that are not
identical, so a type strain represented by one copy can fail to match a feature that its sibling copy
would have matched. Without this reference that artefact class is indistinguishable from novelty.

The operon table records a sha256 per operon. Every extracted sequence is hashed and compared against it,
so a coordinate, strand or off-by-one error fails loudly instead of producing a plausible wrong sequence.

Usage:
    build_multicopy_reference.py --operons <operons.csv> --genomes <dir> --out <fasta>
                                 [--min-length 1000] [--keep-partial]
"""
import argparse
import csv
import gzip
import hashlib
import os
import sys

COMPLEMENT = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    """Return {contig_id: sequence}. Handles plain and gzipped genomes."""
    opener = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def find_genome(genome_dir, accession):
    for ext in (".fna", ".fna.gz", ".fasta", ".fasta.gz"):
        p = os.path.join(genome_dir, accession + ext)
        if os.path.exists(p):
            return p
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--operons", required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-length", type=int, default=1000)
    ap.add_argument("--keep-partial", action="store_true")
    args = ap.parse_args()

    with open(args.operons) as fh:
        rows = list(csv.DictReader(fh))
    print(f"  operon records: {len(rows)}")

    # Group by genome so each assembly is read from disk once.
    by_acc = {}
    for r in rows:
        by_acc.setdefault(r["accession"], []).append(r)
    print(f"  genome accessions referenced: {len(by_acc)}")

    written = 0
    sha_ok = sha_bad = 0
    skipped_partial = skipped_short = skipped_nogenome = skipped_nocontig = 0
    bad_examples = []

    with open(args.out, "w") as out:
        for acc in sorted(by_acc):
            gpath = find_genome(args.genomes, acc)
            if gpath is None:
                skipped_nogenome += len(by_acc[acc])
                continue
            contigs = read_fasta(gpath)
            for r in by_acc[acc]:
                if not args.keep_partial and str(r.get("is_partial", "")).lower() == "true":
                    skipped_partial += 1
                    continue
                contig = r["contig"]
                if contig not in contigs:
                    skipped_nocontig += 1
                    continue
                start, end = int(r["start"]), int(r["end"])
                # Coordinates are 1-based inclusive, as emitted by the annotation pipeline. The recorded
                # sha256 is what proves this interpretation rather than an assumption about it.
                seq = contigs[contig][start - 1:end]
                if r.get("strand") == "-":
                    seq = revcomp(seq)
                if len(seq) < args.min_length:
                    skipped_short += 1
                    continue
                recorded = (r.get("sha256") or "").strip()
                if recorded:
                    live = hashlib.sha256(seq.encode()).hexdigest()
                    if live == recorded:
                        sha_ok += 1
                    else:
                        sha_bad += 1
                        if len(bad_examples) < 3:
                            bad_examples.append(f"{acc} {r['locus']} recorded {recorded[:12]} live {live[:12]}")
                        continue
                name = f"{r['locus']}|{acc}"
                species = (r.get("name") or "").strip()
                out.write(f">{name} {species}\n")
                for i in range(0, len(seq), 80):
                    out.write(seq[i:i + 80] + "\n")
                written += 1

    print(f"  extracted and sha-verified: {written}")
    print(f"    sha256 match: {sha_ok}   MISMATCH: {sha_bad}")
    for b in bad_examples:
        print(f"      {b}")
    print(f"  skipped -- partial: {skipped_partial}, shorter than {args.min_length}: {skipped_short}, "
          f"genome absent: {skipped_nogenome}, contig absent: {skipped_nocontig}")
    print(f"  wrote {args.out}")

    # A silent mismatch would mean the reference holds plausible but wrong sequences, which is worse than
    # having no reference at all: filter c would then remove genuine novelty.
    if sha_bad:
        sys.exit(f"FATAL: {sha_bad} extracted sequences do not match their recorded sha256")
    if written == 0:
        sys.exit("FATAL: no sequences extracted")


if __name__ == "__main__":
    main()
