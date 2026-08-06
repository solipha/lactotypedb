#!/usr/bin/env python3
"""Guard for RUN.json, the deposit manifest. Standalone, build-only.

    python3 validation/guard_manifest.py
    python3 validation/guard_manifest.py --self-test

RUN.json records a sha256 for every hashed file the deposit ships. That claim is only worth
something if something checks it, so this guard asks two questions, kept separate because they
fail differently:

  COVERAGE   is every shipped file named in the manifest, and every manifest entry on disk?
             Asserted as set equality in both directions rather than as a count. Deleting one
             correct row and adding one spurious row leaves the count unchanged.

  INTEGRITY  does each file's sha256 on disk equal the one recorded? The bytes are hashed and the
             verdict recomputed, rather than read from a provenance column.

Two files under the deposit are excluded from coverage by name: RUN.json, which cannot hash
itself, and the browsable workbook, a rendering of the tables that is deliberately not part
of the reproducibility contract. Both must still be present; their absence is caught.

FAIL-capable by construction: `--self-test` copies the deposit, corrupts one file and deletes
another, and requires the checks to catch both. It never touches the real deposit.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import version  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The deposit path is imported from version.OUTPUT_ROOT, which is its one definition.
DEPOSIT = os.path.join(REPO, version.OUTPUT_ROOT)
SELF = "RUN.json"
# The workbook is a rendering of the tables, deliberately not hashed into RUN.json (mirrors
# supplement.XLSX). Exempt from coverage like RUN.json, but still required to be on disk.
RENDERINGS = {f"lactotypedb_{version.VERSION}.xlsx"}
EXEMPT = {SELF} | RENDERINGS


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check(root: str) -> list[str]:
    """Return a list of problems. Empty means the manifest covers the bytes and they match."""
    problems: list[str] = []
    manifest = os.path.join(root, SELF)
    if not os.path.isfile(manifest):
        return [f"{SELF} is absent from {root}"]

    recorded = json.load(open(manifest, encoding="utf-8"))["outputs"]

    on_disk = set()
    for dirpath, _, filenames in os.walk(root):
        for fn in sorted(filenames):                       # sorted, so walk order cannot affect the result
            on_disk.add(os.path.relpath(os.path.join(dirpath, fn), root))

    for name in sorted(EXEMPT):
        if name not in on_disk:
            problems.append(f"{name} missing from the deposit")
    for name in sorted(RENDERINGS & set(recorded)):
        problems.append(f"{name} is a rendering and must not be recorded in the manifest")
    shipped, claimed = on_disk - EXEMPT, set(recorded)

    for rel in sorted(shipped - claimed):
        problems.append(f"COVERAGE shipped but not in the manifest: {rel}")
    for rel in sorted(claimed - shipped):
        problems.append(f"COVERAGE in the manifest but not on disk: {rel}")
    for rel in sorted(claimed & shipped):
        got = sha256(os.path.join(root, rel))
        if got != recorded[rel]:
            problems.append(f"INTEGRITY {rel}: recorded {recorded[rel][:16]}..., actual {got[:16]}...")
    return problems


def self_test() -> int:
    """Corrupt a copy and require both checks to fire. Never touches the real deposit."""
    with tempfile.TemporaryDirectory() as tmp:
        root = os.path.join(tmp, "deposit")
        shutil.copytree(DEPOSIT, root)                     # copy, never symlink: writing through one corrupts the original

        if check(root):
            raise AssertionError("an untouched copy of the deposit already fails; "
                                 "the self-test cannot prove anything from here")
        print("  PASS  an untouched copy of the deposit passes")

        recorded = sorted(json.load(open(os.path.join(root, SELF), encoding="utf-8"))["outputs"])
        victim, removed = recorded[0], recorded[-1]

        with open(os.path.join(root, victim), "ab") as fh:  # one byte, nothing else changed
            fh.write(b"x")
        problems = check(root)
        if not any(p.startswith("INTEGRITY") and victim in p for p in problems):
            raise AssertionError(f"appending one byte to {victim} was NOT caught as an "
                                 f"integrity failure; got: {problems}")
        print(f"  PASS  a single appended byte in {victim} is caught (INTEGRITY)")

        os.unlink(os.path.join(root, removed))
        problems = check(root)
        if not any(p.startswith("COVERAGE") and removed in p for p in problems):
            raise AssertionError(f"deleting {removed} was NOT caught as a coverage failure; "
                                 f"got: {problems}")
        print(f"  PASS  a deleted file ({removed}) is caught (COVERAGE)")

    print("guard_manifest --self-test: both checks proven able to go to FAIL.")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return self_test()

    problems = check(DEPOSIT)
    if problems:
        for p in problems:
            print(f"  {p}", file=sys.stderr)
        raise AssertionError(f"RUN.json does not describe the deposited bytes: "
                             f"{len(problems)} problem(s) above")

    n = len(json.load(open(os.path.join(DEPOSIT, SELF), encoding="utf-8"))["outputs"])
    print(f"  PASS  RUN.json covers all {n} hashed files as a set, both directions")
    print(f"  PASS  all {n} recorded sha256 values recomputed and matching")
    print("guard_manifest: the manifest covers every hashed output exactly, and the bytes match.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
