#!/usr/bin/env python3
"""E1 gate: the classifier's inputs are what they must be. Every assertion can go to FAIL.

A verification table in a document is a claim. This is the check.

Why the regions are hashed order-independently. A plain sha256 of a region FASTA is not stable
across vsearch versions: the content is byte-identical but the RECORD ORDER differs (measured;
an unsorted order treated as meaningful). Hashing the sorted (id, seq) set is sensitive
to every sequence and every id while being blind to the one thing that legitimately varies. Hashing
the file instead would fail on a correct rebuild, and a check that cries wolf gets disabled.

The reference differs. It is written by this repository's own code from a frozen snapshot, so it is
byte-identical, and it is hashed as bytes.
"""
from __future__ import annotations

import csv
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_canonical_species as canon  # noqa: E402

CL = os.path.join(canon.ROOT, "outputs", "classifier")

# Byte-identity. This file is written from a frozen snapshot, so nothing may vary.
REFERENCE_SHA256 = "8ae9c7dacbf5161e301153486e461e82559ece74202b48d77ac5b110c77b136b"

# Content-identity, order-independent. Measured on vsearch 2.31.0 / trimragged.
REGION_CONTENT = {
    "V1-V2": ("1eb260ba531c", 460), "V1-V3": ("0ad4977fdfdb", 460), "V3": ("435d0c664279", 460),
    "V3-V4": ("7ab687464bc6", 460), "V3-V5": ("436044b69f85", 460), "V4": ("c0c9b2585ef5", 460),
    "V4-V5": ("21de89f86f0b", 460), "V5-V6": ("95e0a138ce66", 460), "V6": ("ae3680a66f1f", 460),
}
CONSPECIFICS = 10329


def read_fasta(fp):
    recs, i, buf = [], None, []
    for line in open(fp):
        if line.startswith(">"):
            if i:
                recs.append((i, "".join(buf)))
            i, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if i:
        recs.append((i, "".join(buf)))
    return recs


def content_sha(fp):
    h = hashlib.sha256()
    recs = read_fasta(fp)
    for k, s in sorted(recs):
        h.update(f"{k}\t{s}\n".encode())
    return h.hexdigest()[:12], len(recs)


def main():
    fails = []

    ref = os.path.join(CL, "db", "unassigner_species.fasta")
    got = hashlib.sha256(open(ref, "rb").read()).hexdigest()
    print(f"  reference bytes      : {got[:12]}  want {REFERENCE_SHA256[:12]}")
    if got != REFERENCE_SHA256:
        fails.append(f"reference sha {got[:12]} != {REFERENCE_SHA256[:12]}")

    # It is handed to no tool, so it must still be unwritable. `unassign --db_dir` destroyed it once.
    if os.access(ref, os.W_OK):
        fails.append("the deposited reference is WRITABLE; a tool can destroy it (chmod 444)")
    print(f"  reference read-only  : {'yes' if not os.access(ref, os.W_OK) else 'NO - unprotected'}")

    print(f"  {'region':10s} {'n':>5s}  content-sha  verdict")
    for r, (want, wn) in sorted(REGION_CONTENT.items()):
        fp = os.path.join(CL, "regions", f"{r}.fasta")
        if not os.path.exists(fp):
            fails.append(f"region {r} missing")
            print(f"  {r:10s} {'-':>5s}  {'-':12s}  MISSING")
            continue
        s, n = content_sha(fp)
        ok = (s == want and n == wn)
        if not ok:
            fails.append(f"region {r}: content {s}/{n} != {want}/{wn}")
        print(f"  {r:10s} {n:5d}  {s}  {'OK' if ok else 'DIFFERS'}")

    cs = os.path.join(CL, "validation", "family_conspecifics.fasta")
    n_cs = len(read_fasta(cs))
    print(f"  conspecifics         : {n_cs}  want {CONSPECIFICS}")
    if n_cs != CONSPECIFICS:
        fails.append(f"conspecifics {n_cs} != {CONSPECIFICS}")

    labels = canon.canonical_labels()
    species = {v for v in labels.values()}
    genera = {v.split()[0] for v in labels.values()}
    print(f"  canonical basis      : {len(labels)} entries / {len(species)} species / {len(genera)} genera")
    if (len(labels), len(species), len(genera)) != (canon.EXPECT_ENTRIES, canon.EXPECT_SPECIES,
                                                    canon.EXPECT_GENERA):
        fails.append("canonical basis moved")

    # All three methods read the same reference. A comparison across different references measures the references.
    der = os.path.join(CL, "db", "dada2_species_reference.fasta")
    if os.path.exists(der):
        a = {k: s for k, s in read_fasta(ref)}
        b = {k: s for k, s in read_fasta(der)}
        same = a == b
        print(f"  dada2 derived ref    : same SEQUENCES as the deposit: {same}")
        if not same:
            fails.append("the derived dada2 reference's sequences differ from the deposit's - only "
                         "the LABELS may differ")

    print()
    if fails:
        for f in fails:
            print(f"  FAIL: {f}")
        sys.exit(1)
    print("  PASS: every classifier input is what it must be.")


if __name__ == "__main__":
    main()
