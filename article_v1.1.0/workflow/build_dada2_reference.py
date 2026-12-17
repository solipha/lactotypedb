#!/usr/bin/env python3
"""A derived reference for dada2::assignSpecies. The deposited reference is never patched.

dada2::assignSpecies parses Genus and Species from the reference file it is handed, so unlike Unassigner
(which keys on the accession and can be re-mapped at scoring time) its ground truth must be correct
before it runs. Its contract, read from the function body:

    if (!length(unlist(strsplit(ids[[1]], "\\s"))) >= 3)
        stop("Incorrect reference file format for assignSpecies.")

so each header must be ">ID Genus species" - at least three whitespace-separated tokens.

This writes the same 460 sequences with canonical labels from build_canonical_species. The
deposited outputs/classifier/db/unassigner_species.fasta is read-only and stays byte-identical:
its headers carry the source record's organism name, which is a provenance fact worth keeping, not
an error to overwrite. Deriving rather than patching keeps both facts.

Sequences are emitted verbatim, with no ambiguity stripping. assignSpecies is an exact substring match,
so deleting IUPAC positions would silently change what is being matched; ambiguous QUERIES are
excluded at scoring time and disclosed instead (the function hard-errors on them by contract).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_canonical_species as canon  # noqa: E402

ROOT = canon.ROOT
REF = canon.REF
OUT = os.path.join(ROOT, "outputs", "classifier", "db", "dada2_species_reference.fasta")


def read_fasta(fp):
    acc, buf = None, []
    for line in open(fp):
        if line.startswith(">"):
            if acc:
                yield acc, "".join(buf)
            acc = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if acc:
        yield acc, "".join(buf)


def main():
    labels = canon.canonical_labels()
    n = 0
    relabelled = []
    with open(OUT, "w") as f:
        for acc, seq in read_fasta(REF):
            sp = labels[acc]
            if len(sp.split()) < 2:
                sys.exit(f"FAIL: {acc} canonical label {sp!r} is not a binomial; assignSpecies "
                         f"requires '>ID Genus species' and would reject the whole file")
            f.write(f">{acc} {sp}\n{seq}\n")
            n += 1
    if n != canon.EXPECT_ENTRIES:
        sys.exit(f"FAIL: wrote {n} entries, expected {canon.EXPECT_ENTRIES}")

    # This file exists for the labels, so the difference from the deposit's own labels is reported.
    # Comparing normalise(source) against canonical would be vacuous: the curated rename applies to
    # both sides and cancels, hiding the very entry it exists to fix.
    src = {}
    for line in open(REF):
        if line.startswith(">"):
            p = line[1:].rstrip("\n").split(None, 1)
            src[p[0]] = p[1].strip() if len(p) > 1 else ""
    same = subsp = 0
    for acc, sp in labels.items():
        raw = src[acc]
        if raw == sp:
            same += 1
        elif canon._SUBSP.sub("", raw) == sp:
            subsp += 1
        else:
            relabelled.append((acc, raw, sp))

    print(f"  wrote {OUT}")
    print(f"  entries: {n}   distinct species: {len(set(labels.values()))}")
    print(f"  headers identical to the deposit      : {same}")
    print(f"  differ only by subsp. collapse        : {subsp}  (by design; the basis is 434 species)")
    print(f"  differ in genus                       : {len(relabelled)}")
    for acc, was, now in sorted(relabelled):
        print(f"    {acc:18s} {was!r} -> {now!r}")
    print("  the deposited reference is not modified (read-only, byte-identical).")


if __name__ == "__main__":
    main()
