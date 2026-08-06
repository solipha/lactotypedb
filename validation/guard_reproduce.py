#!/usr/bin/env python3
"""Reproduction guard, proving a rebuild yields the same database as the deposit.

The reproducibility contract is sequence-level, not byte-level: a rebuild from the frozen inputs
must produce, for every record, an identical 16S sequence and an identical representative-genome
accession. Ancillary provenance may differ benignly and is outside the contract. `staging.csv`
records file-level hashes that move with a genome's compression/format, and the whole-genome ANI
tables move when a re-fetched GenBank assembly is revised in place. Those never change the database.

    python3 validation/guard_reproduce.py <rebuilt_output_root>   # compare a rebuild to the deposit
    python3 validation/guard_reproduce.py --self-test             # prove it catches a changed sequence
"""
from __future__ import annotations

import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import version  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPOSIT = os.path.join(REPO, version.OUTPUT_ROOT)


def _fasta_by_name(path: str) -> dict[str, str]:
    """name (FASTA header field 0, before the first '|') -> upper-cased sequence."""
    out: dict[str, str] = {}
    name, seq = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(seq).upper()
                name, seq = line[1:].split("|")[0].strip(), []
            else:
                seq.append(line.strip())
    if name is not None:
        out[name] = "".join(seq).upper()
    return out


def _rep_by_code(root: str) -> dict[str, str]:
    """lpsn_id -> representative_genome accession."""
    with open(os.path.join(root, "tables", "representative_genome.csv"), newline="", encoding="utf-8") as fh:
        return {r["lpsn_id"]: r["accession"] for r in csv.DictReader(fh)}


def compare(deposit: str, other: str) -> list[str]:
    """Contract violations between two builds. Empty means the database reproduced."""
    problems: list[str] = []
    da, ot = _fasta_by_name(f"{deposit}/lactotypedb.fasta"), _fasta_by_name(f"{other}/lactotypedb.fasta")
    if set(da) != set(ot):
        problems.append(f"record set differs: only-deposit {sorted(set(da) - set(ot))[:5]}, "
                        f"only-rebuild {sorted(set(ot) - set(da))[:5]}")
    for n in sorted(set(da) & set(ot)):
        if da[n] != ot[n]:
            problems.append(f"16S sequence differs for record {n!r}")
    rd, ro = _rep_by_code(deposit), _rep_by_code(other)
    if set(rd) != set(ro):
        problems.append("representative-genome code set differs")
    for c in sorted(set(rd) & set(ro)):
        if rd[c] != ro[c]:
            problems.append(f"representative genome differs for code {c}: {rd[c]} vs {ro[c]}")
    return problems


def self_test() -> int:
    """Non-vacuity: a rebuild with one sequence changed is caught, and the deposit must
    reproduce itself cleanly. Uses a copy; the real deposit is never touched."""
    import shutil
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        other = os.path.join(tmp, "outputs")
        shutil.copytree(DEPOSIT, other)
        if compare(DEPOSIT, other):
            raise AssertionError("the deposit does not match an untouched copy of itself")
        print("  PASS  the deposit reproduces itself cleanly")
        fa = f"{other}/lactotypedb.fasta"
        lines = open(fa, encoding="utf-8").read().splitlines()
        for i, ln in enumerate(lines):
            if not ln.startswith(">") and len(ln) > 10:
                lines[i] = ("C" if ln[0] != "C" else "A") + ln[1:]
                break
        with open(fa, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")
        if not any("sequence differs" in p for p in compare(DEPOSIT, other)):
            raise AssertionError("self-test FAILED: a changed 16S sequence was NOT caught")
        print("  PASS  a changed 16S sequence is caught (guard is non-vacuous)")
    print("guard_reproduce --self-test: the contract check is capable of going to FAIL.")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return self_test()
    if len(sys.argv) < 2:
        print("usage: guard_reproduce.py <rebuilt_output_root> | --self-test", file=sys.stderr)
        return 2
    problems = compare(DEPOSIT, sys.argv[1])
    if problems:
        for p in problems[:20]:
            print(f"  {p}", file=sys.stderr)
        raise AssertionError(f"reproduction FAILED: {len(problems)} contract violation(s)")
    n = len(_fasta_by_name(f"{DEPOSIT}/lactotypedb.fasta"))
    print(f"  PASS  all {n} records reproduce: identical 16S sequence and representative genome")
    print("guard_reproduce: the rebuild is the same database (sequence + representative-genome contract).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
