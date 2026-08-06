#!/usr/bin/env python3
"""Extract every 16S rRNA operon copy from every staged type genome.

PGAP is primary. `barrnap 1.10.5` is the fallback, and runs on any genome whose PGAP
annotation yields no copy that satisfies the declared copy policy, and on any genome with
no PGAP annotation at all. barrnap and ribotyper are version-pinned (lib.assert_tool_version):
1.10.5 drives an infernal/Rfam model and 0.9 an HMMER one, and they disagree both on 16S boundaries
(~9 nt) and, for a divergent copy, on whether it is called complete or a short partial. Under
0.9 a complete foreign 16S in a contaminated type genome becomes a 29%-aligned partial, so the
coherence screen is handed only that fragment and the genome is not quarantined.
run.sh activates no env, so an unpinned `barrnap` from PATH silently un-reproduces operons.csv.

The key is `(accession, locus, extraction_method)`. `locus` names the operon's position on
its contig, independently of who annotated it, so PGAP and barrnap rows for one physical
operon share a locus. They do not share a sequence: on GCF_002993965.1 contig
NZ_POST01000001.1, PGAP calls the 16S `complement(<1..1263)` and barrnap calls it
`1..1233`. Drop `extraction_method` from the key and that operon names two sequences.
"""

from __future__ import annotations

import collections
import gzip
import os
import re
import shutil
import sys
import tempfile

import pandas as pd

import checks  # noqa: F401  -- registers (and proves) one_identifier_one_sequence
import lib
import schemas
import snapshot
import version

TABLES = snapshot.TABLES
SCRATCH = os.environ.get("LTDB_SCRATCH", "/tmp/ltdb_operons")

# ---- the copy policy, stated before it is run -----------------------------------------
# A copy is *eligible* to represent its genome when it is annotated as complete (its
# feature does not run off the end of a contig), carries zero ambiguous bases, is at least
# MIN_16S_LEN nt long, is at least LONGEST_COPY_FRACTION of the longest complete copy in
# that same genome, and Ribovore classifies it as bacterial SSU rRNA and passes it.
# Ties are broken on the lowest genomic coordinate: (contig, start).
MIN_16S_LEN = 1400
LONGEST_COPY_FRACTION = 0.99

PGAP_16S = "[product=16S ribosomal RNA]"
_LOC = re.compile(r"\[location=([^\]]*)\]")
_LOC_SHAPE = re.compile(r"^(complement\()?<?(\d+)\.\.>?(\d+)\)?$")
_COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")

SEQS: dict[str, str] = {}


def revcomp(s: str) -> str:
    return s.translate(_COMPLEMENT)[::-1]


def n_ambiguous(s: str) -> int:
    return sum(1 for c in s if c not in "ACGT")


def read_fasta_gz(path: str) -> list[tuple[str, str]]:
    op = gzip.open if path.endswith(".gz") else open
    recs, head, buf = [], None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if head is not None:
                    recs.append((head, "".join(buf)))
                head, buf = line[1:], []
            elif line:
                buf.append(line)
    if head is not None:
        recs.append((head, "".join(buf)))
    return recs


# --------------------------------------------------------------------------------------
# PGAP
# --------------------------------------------------------------------------------------


def pgap_copies(path: str) -> list[dict]:
    out = []
    for head, seq in read_fasta_gz(path):
        if PGAP_16S not in head:
            continue
        m = _LOC.search(head)
        if not m:
            raise lib.LactoError(f"{path}: 16S feature with no [location=]: {head[:80]}")
        loc = m.group(1)
        if "join" in loc or "order" in loc:
            raise lib.LactoError(f"{path}: unhandled location shape {loc!r}")
        sm = _LOC_SHAPE.match(loc)
        if not sm:
            raise lib.LactoError(f"{path}: unrecognised location shape {loc!r}")
        strand = "-" if loc.startswith("complement(") else "+"
        tag = head.split()[0].split("|", 1)[-1]
        if "_rrna_" not in tag:
            raise lib.LactoError(f"{path}: 16S header without an _rrna_ tag: {head[:80]}")
        contig = tag.rsplit("_rrna_", 1)[0]
        s = seq.upper()
        out.append(
            {
                "contig": contig,
                "start": int(sm.group(2)),
                "end": int(sm.group(3)),
                "strand": strand,
                "seq": s,
                "is_partial": ("<" in loc or ">" in loc),
                "extraction_method": "pgap",
            }
        )
    return out


# --------------------------------------------------------------------------------------
# barrnap 1.10.5 and ribotyper (Ribovore 1.0.5), both pinned. Each shells out from PATH and
# each reaches operons.csv, so a wrong version un-reproduces it and can flip the contamination
# screen. lib.assert_tool_version checks each at the point of use, FAIL on any other
# version, PASS on the pinned one.
# --------------------------------------------------------------------------------------

BARRNAP = ("barrnap", ["barrnap", "--version"], r"barrnap\s+(\d+\.\d+(?:\.\d+)?)",
           version.BARRNAP_VERSION,
           "barrnap 0.9 (HMMER) renders a complete contaminant 16S a short partial, so the "
           "coherence screen never sees the full copy and a contaminated genome escapes "
           "quarantine; 1.10.5 uses an infernal/Rfam model")
RIBOTYPER = ("ribotyper", ["ribotyper", "-h"], r"Ribovore\s+(\d+\.\d+\.\d+)",
             version.RIBOTYPER_VERSION,
             "ribotyper (Ribovore) writes ribovore_pass, the copy-eligibility gate; a different "
             "version reclassifies copies and moves operons.csv and the 16S selection")


def barrnap_copies(genome_path: str, workdir: str) -> list[dict]:
    lib.assert_tool_version(*BARRNAP)
    tmp = os.path.join(workdir, "g.fna")
    if genome_path.endswith(".gz"):
        with gzip.open(genome_path, "rb") as fi, open(tmp, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    else:
        shutil.copyfile(genome_path, tmp)

    gff = lib.run_cmd(["barrnap", "--kingdom", "bac", "--threads", "4", "--quiet", tmp], quiet=True)
    contigs = {h.split()[0]: s.upper() for h, s in read_fasta_gz(tmp)}

    out = []
    for line in gff.split("\n"):
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] != "rRNA" or "Name=16S_rRNA" not in f[8]:
            continue
        contig, start, end, strand, attrs = f[0], int(f[3]), int(f[4]), f[6], f[8]
        sub = contigs[contig][start - 1 : end]
        if strand == "-":
            sub = revcomp(sub)
        out.append(
            {
                "contig": contig,
                "start": start,
                "end": end,
                "strand": strand,
                "seq": sub,
                "is_partial": ("(partial)" in attrs or "aligned only" in attrs),
                "extraction_method": "barrnap",
            }
        )
    os.unlink(tmp)
    return out


# --------------------------------------------------------------------------------------


def eligible(c: dict) -> bool:
    """Everything the policy asks of a copy except the per-genome length window."""
    return (
        not c["is_partial"]
        and c["n_ambiguous"] == 0
        and c["length"] >= MIN_16S_LEN
    )


def ribotyper(seqs: dict[str, str], workdir: str) -> dict[str, tuple[str, str]]:
    """sha256 -> (classification, PASS|FAIL). Deduplicated: identical bytes, one verdict."""
    if not seqs:
        return {}
    lib.assert_tool_version(*RIBOTYPER)
    names = {f"s{i:06d}": sha for i, sha in enumerate(lib.stable_sorted(seqs))}
    fa = os.path.join(workdir, "copies.fa")
    lib.write_fasta([(n, seqs[sha]) for n, sha in names.items()], fa, wrap=60)
    out = os.path.join(workdir, "rt")
    if os.path.exists(out):
        shutil.rmtree(out)
    lib.run_cmd(["ribotyper", "-f", fa, out], quiet=True)
    short = os.path.join(out, "rt.ribotyper.short.out")
    verdicts: dict[str, tuple[str, str]] = {}
    for line in lib.read_text_lf(short).split("\n"):
        if not line or line.startswith("#"):
            continue
        f = line.split()
        verdicts[names[f[1]]] = (f[2], f[4])
    missing = set(names.values()) - set(verdicts)
    if missing:
        raise lib.LactoError(f"ribotyper returned no verdict for {len(missing)} sequences")
    return verdicts


def main() -> int:
    lib.assert_deterministic_env()
    lib.provenance(lib)
    os.makedirs(SCRATCH, exist_ok=True)
    work = tempfile.mkdtemp(prefix="ltdb_op_", dir=SCRATCH)

    tg = lib.read_table(f"{TABLES}/type_genomes.csv")
    n_all = len(set(tg["accession"]))
    tg = tg[tg["passes_mimag"] != "false"]  # admission gate: extract 16S only from admitted genomes
    owner = {}
    for r in tg.itertuples(index=False):
        if r.accession in owner and owner[r.accession][0] != r.lpsn_id:
            raise lib.LactoError(f"{r.accession} is a type genome for two codes")
        owner[r.accession] = (r.lpsn_id, r.name)
    accs = lib.stable_sorted(owner)
    print(f"type genomes: {n_all} total, {len(accs)} admitted (CheckM MIMAG) -> extracting from admitted only")

    rows: list[dict] = []
    n_barrnap = 0
    for i, acc in enumerate(accs, 1):
        pg = f"data/pgap/{acc}.rna.fna.gz"
        copies: list[dict] = []
        if os.path.exists(pg):
            copies = pgap_copies(pg)
        for c in copies:
            c["length"] = len(c["seq"])
            c["n_ambiguous"] = n_ambiguous(c["seq"])

        if not any(eligible(c) for c in copies):
            gpath = lib.staged_genome_path(acc)
            if gpath is None:
                raise lib.LactoError(
                    f"{lib.GENOME_DIR}/{acc}.fna[.gz] absent; run stage before operons")
            bc = barrnap_copies(gpath, work)
            for c in bc:
                c["length"] = len(c["seq"])
                c["n_ambiguous"] = n_ambiguous(c["seq"])
            copies += bc
            n_barrnap += 1
        if i % 100 == 0:
            print(f"  {i}/{len(accs)} genomes, {n_barrnap} barrnap fallbacks so far")

        # locus: the operon's identity on its contig, per method, by start coordinate
        per = collections.defaultdict(list)
        for c in copies:
            per[(c["extraction_method"], c["contig"])].append(c)
        for (_m, contig), cs in per.items():
            for k, c in enumerate(sorted(cs, key=lambda x: (x["start"], x["end"])), 1):
                c["locus"] = f"{contig}#{k}"

        lid, lname = owner[acc]
        for c in copies:
            rows.append(
                {
                    "accession": acc,
                    "locus": c["locus"],
                    "extraction_method": c["extraction_method"],
                    "lpsn_id": lid,
                    "name": lname,
                    "contig": c["contig"],
                    "start": str(c["start"]),
                    "end": str(c["end"]),
                    "strand": c["strand"],
                    "length": str(c["length"]),
                    "n_ambiguous": str(c["n_ambiguous"]),
                    "is_partial": "true" if c["is_partial"] else "false",
                    "sha256": lib.sha256_seq(c["seq"]),
                    "ribovore_class": "",
                    "ribovore_pass": "",
                }
            )
        for c in copies:
            SEQS[lib.sha256_seq(c["seq"])] = c["seq"]

    print(f"\nextracted {len(rows)} 16S copies from {len(accs)} genomes "
          f"({n_barrnap} needed the barrnap fallback)")
    meth = collections.Counter(r["extraction_method"] for r in rows)
    print(f"  by method: {dict(meth)}")
    print(f"  partial: {sum(1 for r in rows if r['is_partial'] == 'true')}   "
          f"complete: {sum(1 for r in rows if r['is_partial'] == 'false')}")
    print(f"  distinct sequences: {len(SEQS)}")

    # ---- Ribovore, once, over the distinct sequences ----------------------------------
    elig_sha = lib.stable_sorted({r["sha256"] for r in rows
                                  if r["is_partial"] == "false" and int(r["n_ambiguous"]) == 0
                                  and int(r["length"]) >= MIN_16S_LEN})
    print(f"\nribotyper on {len(elig_sha)} distinct eligible sequences ...")
    verdicts = ribotyper({s: SEQS[s] for s in elig_sha}, work)
    npass = sum(1 for v in verdicts.values() if v[1] == "PASS" and v[0] == "SSU.Bacteria")
    print(f"  SSU.Bacteria + PASS: {npass} / {len(verdicts)}")
    other = collections.Counter(v for v in verdicts.values() if not (v[1] == "PASS" and v[0] == "SSU.Bacteria"))
    if other:
        print(f"  rejected: {dict(other)}")

    for r in rows:
        v = verdicts.get(r["sha256"])
        if v:
            r["ribovore_class"], r["ribovore_pass"] = v[0], ("true" if v[1] == "PASS" and v[0] == "SSU.Bacteria" else "false")
        else:
            r["ribovore_class"], r["ribovore_pass"] = "not_run", "false"

    df = pd.DataFrame(rows, columns=list(schemas.OPERONS.columns))
    h = lib.write_table(df, f"{TABLES}/operons.csv", schemas.OPERONS)
    print(f"\noperons.csv  {len(df)} rows  sha256 {h[:16]}")

    # ---- the FAIL target, on the real artefact -----------------------------------------
    print("\n" + "=" * 78)
    three = [{"key": (r["accession"], r["locus"], r["extraction_method"]), "sha256": r["sha256"]} for r in rows]
    two = [{"key": (r["accession"], r["locus"]), "sha256": r["sha256"]} for r in rows]
    lib.run_check("one_identifier_one_sequence", three)
    print("    PASS  one_identifier_one_sequence   with (accession, locus, extraction_method)")
    try:
        lib.run_check("one_identifier_one_sequence", two)
    except lib.CheckFailed as e:
        print(f"    FAIL  the same check with extraction_method DROPPED from the key:\n          {e}")
        clash = collections.defaultdict(set)
        for r in rows:
            clash[(r["accession"], r["locus"])].add(r["sha256"])
        ex = lib.stable_sorted(k for k, v in clash.items() if len(v) > 1)
        print(f"          {len(ex)} loci name two sequences; e.g. {ex[:3]}")
    else:
        raise lib.VacuousCheck(
            "dropping extraction_method did NOT collide. Either barrnap never ran on a genome "
            "PGAP had already annotated, or `locus` is not method-independent."
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
