#!/usr/bin/env python3
"""Extract the multi-copy rrn reference from operon coordinates and type-strain genomes.

Filter c of the novelty cascade asks whether a feature ruled out of every type strain would have matched
a different rrn copy of one of those same strains. A genome carries several rrn operons that are not
identical, so a type strain represented by one copy can fail to match a feature that its sibling copy
would have matched. Without this reference that artefact class is indistinguishable from novelty.

The operon table records a sha256 per operon. Every extracted sequence is hashed and compared against it,
so a coordinate, strand or off-by-one error fails loudly instead of producing a plausible wrong sequence.

A genome the build quarantined as contaminated is dropped whole. Its copies below the family boundary
belong to another organism, and a variant matching one would be withdrawn as a further copy of a
type-strain genome. The operon table holds a barrnap call beside the PGAP call of the same locus for
some genomes, and both carry the same locus identifier. A barrnap record overlapping a PGAP record of
the same genome, contig and strand is dropped, PGAP being the source the build prefers, so each locus
is written once and each record identifier names one sequence. The PGAP call is kept where the
barrnap call of the locus is longer; on the release's operon table that happens once, a PGAP call
1,371 nt long against a barrnap call of 1,503 nt from the same start, and every amplicon region
step 3 cuts lies within the shorter span. Each record is named <method>:<locus>|<accession>. PGAP and
barrnap number the loci of a contig independently, so the method in the name keeps a barrnap locus
PGAP did not call apart from a PGAP locus that carries the same number, and the run stops only where
one name would still name two sequences.

Usage:
    build_multicopy_reference.py --operons <operons.csv> --genomes <dir>
                                 --quarantine <qc_contaminated_genomes.csv> --out <fasta>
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
    ap.add_argument("--quarantine", required=True,
                    help="the release's qc_contaminated_genomes.csv; every accession in it is dropped")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-length", type=int, default=1000)
    ap.add_argument("--keep-partial", action="store_true")
    args = ap.parse_args()

    with open(args.operons) as fh:
        rows = list(csv.DictReader(fh))
    print(f"  operon records: {len(rows)}")
    with open(args.quarantine) as fh:
        quarantined = {r["accession"] for r in csv.DictReader(fh)}
    known = {r["accession"] for r in rows}
    unknown = sorted(quarantined - known)
    if unknown:
        sys.exit(f"FATAL: quarantined accessions absent from the operon table: {unknown}")

    # Group by genome so each assembly is read from disk once.
    by_acc = {}
    for r in rows:
        by_acc.setdefault(r["accession"], []).append(r)
    print(f"  genome accessions referenced: {len(by_acc)}")
    absent = [a for a in sorted(set(by_acc) - quarantined) if find_genome(args.genomes, a) is None]
    if absent:
        sys.exit(f"FATAL: {len(absent)} of these genomes are not in {args.genomes}, e.g. {absent[:3]}. Build the database release "
                 "again (src/run.sh pipeline frozen <date>), which fetches them, or in a git clone take back the committed files "
                 "(git checkout outputs/classifier workflow/refs).")

    written = 0
    sha_ok = sha_bad = 0
    skipped_partial = skipped_short = 0
    skipped_quarantined = skipped_barrnap_of_pgap = 0
    bad_examples = []
    names = set()

    # The output is written to a temporary file and moved into place only after every check
    # passes, so a run that stops leaves the previous reference untouched.
    tmp = args.out + ".tmp"
    with open(tmp, "w") as out:
        for acc in sorted(by_acc):
            if acc in quarantined:
                skipped_quarantined += len(by_acc[acc])
                continue
            contigs = read_fasta(find_genome(args.genomes, acc))
            # Only a PGAP record this run writes can stand in for a barrnap call of the same locus;
            # a partial or short PGAP call leaves the barrnap copy as the locus's only record.
            pgap_spans = [(r["contig"], r.get("strand"), int(r["start"]), int(r["end"]))
                          for r in by_acc[acc] if r.get("extraction_method") == "pgap"
                          and (args.keep_partial or str(r.get("is_partial", "")).lower() != "true")
                          and int(r["length"]) >= args.min_length]
            for r in by_acc[acc]:
                if not args.keep_partial and str(r.get("is_partial", "")).lower() == "true":
                    skipped_partial += 1
                    continue
                contig = r["contig"]
                if contig not in contigs:
                    out.close()
                    os.remove(tmp)
                    sys.exit(f"FATAL: the file of {acc} in {args.genomes} holds no contig {contig}, so it is not whole")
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
                if r.get("extraction_method") == "barrnap" and any(
                        c == contig and s == r.get("strand") and a <= end and start <= b
                        for c, s, a, b in pgap_spans):
                    skipped_barrnap_of_pgap += 1
                    continue
                name = f"{r['extraction_method']}:{r['locus']}|{acc}"
                if name in names:
                    out.close()
                    os.remove(tmp)
                    sys.exit(f"FATAL: record identifier {name} would name two sequences")
                names.add(name)
                species = (r.get("name") or "").strip()
                out.write(f">{name} {species}\n")
                for i in range(0, len(seq), 80):
                    out.write(seq[i:i + 80] + "\n")
                written += 1

    print(f"  records written: {written}")
    print(f"    sha256 match: {sha_ok}   MISMATCH: {sha_bad}")
    for b in bad_examples:
        print(f"      {b}")
    print(f"  skipped -- quarantined genome: {skipped_quarantined}, partial: {skipped_partial}, "
          f"shorter than {args.min_length}: {skipped_short}, barrnap call of a PGAP locus: "
          f"{skipped_barrnap_of_pgap}")
    print(f"  assemblies written: {len({n.split('|')[-1] for n in names})}")

    # A silent mismatch would mean the reference holds plausible but wrong sequences, which is worse than
    # having no reference at all: filter c would then remove genuine novelty.
    if sha_bad:
        os.remove(tmp)
        sys.exit(f"FATAL: {sha_bad} extracted sequences do not match their recorded sha256")
    if written == 0:
        os.remove(tmp)
        sys.exit("FATAL: no sequences extracted")
    os.replace(tmp, args.out)
    print(f"  wrote {args.out}")


if __name__ == "__main__":
    main()
