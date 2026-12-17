#!/usr/bin/env python3
"""Reproduction guard, proving a rebuild yields the same database as the deposit.

The reproducibility contract covers two files. Every record of `lactotypedb.fasta`, keyed on its
name, must carry an identical 16S sequence, and every code of `tables/representative_genome.csv`,
keyed on `lpsn_id`, an identical representative-genome accession. A name or code that occurs twice
in either tree is a violation. `staging.csv` is outside the contract. It records file-level
hashes, which change with a genome file's compression and sequence headers, no table and no FASTA
record is computed from it, and `src/finalize.py` reads it only to hash it into RUN.json.

    python3 validation/guard_reproduce.py <other_output_root>   # compare this repository's output root with another
    python3 validation/guard_reproduce.py --self-test           # run each comparison, and test three inputs the guard stops on

`bash src/run.sh pipeline frozen`, given the release's snapshot date, rebuilds this repository's
output root (version.OUTPUT_ROOT) in place, so after such a build DEPOSIT holds the rebuild. Without
a date it builds the snapshot that CURRENT.json names. That is the release's snapshot in a fresh
clone, and a live build replaces it with its own. Copy the output root before the build and pass
the copy. The guard stops with exit code 2 on any argument list other than one path or
`--self-test`, on an empty path, when either tree lacks the FASTA or a representative-genome table
with `lpsn_id` and `accession` columns, and when the other tree's copy of either file is this
repository's file itself, reached through the folder, a link to it, or a copy whose files are
symbolic or hard links (`cp -as`, `cp -al`). The comparison would then read this repository's files
twice and pass whatever the build wrote.
"""
from __future__ import annotations

import collections
import csv
import io
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import version  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEPOSIT = os.path.join(REPO, version.OUTPUT_ROOT)
READS = ("lactotypedb.fasta", "tables/representative_genome.csv")   # the two files compare() reads
REP_COLUMNS = {"lpsn_id", "accession"}                               # the columns _rep_rows() reads


def _fasta_records(path: str) -> list[tuple[str, str]]:
    """(name, upper-cased sequence) per record, in file order. The name is header field 0, before
    the first '|'."""
    out: list[tuple[str, str]] = []
    name, seq = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq).upper()))
                name, seq = line[1:].split("|")[0].replace("_", " ").strip(), []
            else:
                seq.append(line.strip())
    if name is not None:
        out.append((name, "".join(seq).upper()))
    return out


def _rep_rows(root: str) -> list[tuple[str, str]]:
    """(lpsn_id, representative_genome accession) per row, in file order."""
    with open(os.path.join(root, "tables", "representative_genome.csv"), newline="", encoding="utf-8") as fh:
        return [(r["lpsn_id"], r["accession"]) for r in csv.DictReader(fh)]


def _repeated(rows: list[tuple[str, str]]) -> list[str]:
    """Keys that occur more than once, sorted."""
    return sorted(k for k, n in collections.Counter(k for k, _ in rows).items() if n > 1)


def compare(here: str, other: str) -> list[str]:
    """Contract violations between two output trees, each named by its path. Empty means the
    database reproduced."""
    problems: list[str] = []
    fa_rows, fo_rows = _fasta_records(f"{here}/lactotypedb.fasta"), _fasta_records(f"{other}/lactotypedb.fasta")
    ra_rows, ro_rows = _rep_rows(here), _rep_rows(other)
    for tree, rows, key in ((here, fa_rows, "record name"), (other, fo_rows, "record name"),
                            (here, ra_rows, "lpsn_id"), (other, ro_rows, "lpsn_id")):
        dup = _repeated(rows)
        if dup:
            problems.append(f"{key} repeated in {tree}: {dup[:5]}")
    da, ot = dict(fa_rows), dict(fo_rows)
    if set(da) != set(ot):
        problems.append(f"record set differs: only in {here} {sorted(set(da) - set(ot))[:5]}, "
                        f"only in {other} {sorted(set(ot) - set(da))[:5]}")
    for n in sorted(set(da) & set(ot)):
        if da[n] != ot[n]:
            problems.append(f"16S sequence differs for record {n!r}")
    rd, ro = dict(ra_rows), dict(ro_rows)
    if set(rd) != set(ro):
        problems.append(f"representative-genome code set differs: only in {here} {sorted(set(rd) - set(ro))[:5]}, "
                        f"only in {other} {sorted(set(ro) - set(rd))[:5]}")
    for c in sorted(set(rd) & set(ro)):
        if rd[c] != ro[c]:
            problems.append(f"representative genome differs for code {c}: {rd[c]} in {here}, {ro[c]} in {other}")
    return problems


def unusable(other: str) -> str | None:
    """Why `other` cannot be compared with this repository's output root, or None if it can."""
    if not other:
        return "the argument is empty"
    for f in READS:
        if not os.path.isfile(f"{DEPOSIT}/{f}"):
            return (f"this repository's {version.OUTPUT_ROOT} has no {f}. Run the build, or in a git clone "
                    f"restore it with git checkout -- {version.OUTPUT_ROOT}")
        if not os.path.isfile(f"{other}/{f}"):
            return f"{other} has no {f}, so it is not an output tree"
        if os.path.samefile(f"{DEPOSIT}/{f}", f"{other}/{f}"):
            return (f"{other}/{f} is this repository's {version.OUTPUT_ROOT}/{f} itself, so the guard would read "
                    "that file twice and pass whatever the build wrote. Pass a copy made before the rebuild")
    for tree in (DEPOSIT, other):
        with open(f"{tree}/{READS[1]}", newline="", encoding="utf-8") as fh:
            header = next(csv.reader(fh), [])
        if not REP_COLUMNS <= set(header):
            return f"{tree}/{READS[1]} lacks one of the columns {sorted(REP_COLUMNS)}. Its header begins {header[:4]}"
    return None


def self_test() -> int:
    """Run each comparison of the guard on copies of the deposit, and check that the guard stops on
    three inputs: the deposit itself, a copy made of symbolic links to it and a copy whose table
    lacks the accession column. An untouched copy must match and be accepted, and each of six changes
    to a copy must be reported with its own message. The deposit is only read."""
    import shutil
    import tempfile

    def rewrite(path, edit):
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(edit(text))

    def first_record(text):
        return ">" + text.split(">")[1]

    def change_base(text):
        lines = text.splitlines()
        i = next(k for k, ln in enumerate(lines) if not ln.startswith(">") and len(ln) > 10)
        lines[i] = ("C" if lines[i][0] != "C" else "A") + lines[i][1:]
        return "\n".join(lines) + "\n"

    def table_rows(edit):
        def apply(text):
            out = io.StringIO()
            csv.writer(out, lineterminator="\n").writerows(edit(list(csv.reader(io.StringIO(text)))))
            return out.getvalue()
        return apply

    def change_accession(rows):
        rows[1][rows[0].index("accession")] = "GCF_999999999.1"
        return rows

    fasta, table = READS
    cases = [
        ("a repeated record", fasta, lambda t: first_record(t) + t, "record name repeated"),
        ("a dropped record", fasta, lambda t: t.replace(first_record(t), "", 1), "record set differs"),
        ("a changed 16S sequence", fasta, change_base, "16S sequence differs"),
        ("a repeated code", table, table_rows(lambda r: r[:2] + r[1:]), "lpsn_id repeated"),
        ("a dropped code", table, table_rows(lambda r: r[:1] + r[2:]), "code set differs"),
        ("a changed representative genome", table, table_rows(change_accession), "representative genome differs"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        untouched = os.path.join(tmp, "untouched")
        shutil.copytree(DEPOSIT, untouched)
        if compare(DEPOSIT, untouched) or unusable(untouched) is not None:
            raise AssertionError("self-test FAILED. An untouched copy does not match the deposit, or is stopped.")
        print("  PASS  an untouched copy is accepted and matches the deposit")
        links = os.path.join(tmp, "links")
        for d, _, files in os.walk(DEPOSIT):
            sub = os.path.join(links, os.path.relpath(d, DEPOSIT))
            os.makedirs(sub, exist_ok=True)
            for f in files:
                os.symlink(os.path.join(d, f), os.path.join(sub, f))
        if unusable(DEPOSIT) is None or unusable(links) is None:
            raise AssertionError("self-test FAILED. The guard does not stop on the deposit itself, or on a copy "
                                 "made of symbolic links to it.")
        print("  PASS  the deposit itself, and a copy made of symbolic links to it, are stopped")
        renamed = os.path.join(tmp, "renamed")
        shutil.copytree(DEPOSIT, renamed)
        rewrite(f"{renamed}/{table}", lambda t: t.replace("accession", "accession_renamed", 1))
        if unusable(renamed) is None:
            raise AssertionError("self-test FAILED. The guard does not stop on a table without an accession column.")
        print("  PASS  a table without an accession column is stopped")
        for i, (what, f, edit, message) in enumerate(cases):
            other = os.path.join(tmp, f"case{i}")
            shutil.copytree(DEPOSIT, other)
            rewrite(f"{other}/{f}", edit)
            if not any(message in p for p in compare(DEPOSIT, other)):
                raise AssertionError(f"self-test FAILED. {what[0].upper() + what[1:]} is not reported as '{message}'.")
            print(f"  PASS  {what} is caught")
    print("guard_reproduce --self-test: the contract check is capable of going to FAIL.")
    return 0


def main() -> int:
    args = sys.argv[1:]
    if args == ["--self-test"]:
        return self_test()
    if len(args) != 1 or args[0].startswith("--"):
        print("usage: guard_reproduce.py <other_output_root> | --self-test", file=sys.stderr)
        return 2
    why = unusable(args[0])
    if why:
        print(f"guard_reproduce: {why}.", file=sys.stderr)
        return 2
    problems = compare(DEPOSIT, args[0])
    if problems:
        for p in problems[:20]:
            print(f"  {p}", file=sys.stderr)
        raise AssertionError(f"reproduction FAILED: {len(problems)} contract violation(s)")
    n, m = len(_fasta_records(f"{DEPOSIT}/lactotypedb.fasta")), len(_rep_rows(DEPOSIT))
    print(f"  PASS  all {n} FASTA records have an identical 16S sequence, and all {m} codes an identical "
          "representative genome")
    print("guard_reproduce: the rebuild is the same database (sequence + representative-genome contract).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
