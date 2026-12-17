#!/usr/bin/env python3
"""Guard for the permission bits of the release archives. Standalone, build-only.

    python3 validation/guard_package_modes.py

tar records the permission bits of each file it reads, and git creates the files of a checkout
under the file-creation mask of the shell: 664 under umask 002, 644 under umask 022. The `--mode`
option on the tar call of src/package_zenodo.sh and src/package_genomes.sh fixes the recorded bits,
so one commit packs to the same bytes from either checkout.

This guard clones the commit at HEAD under each mask, packs both archives in each clone and requires
one sha256 per archive. It then packs with copies of the two scripts that lack `--mode` and shows
the sha256 differing between the masks. A clone holds no genomes, so the genome archive is packed
from three small stand-in files, which tables/staging.csv of the clone is rewritten to list.

The packaging scripts need git and a git checkout. Where either is absent, as in an extracted
source archive, the guard prints SKIP and exits 0.
"""

from __future__ import annotations

import atexit
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
import version  # noqa: E402

# The two masks a checkout is commonly made under. Their checkouts differ in the group-write bit.
MASKS = (0o022, 0o002)
SOURCE_SCRIPT = "src/package_zenodo.sh"
GENOME_SCRIPT = "src/package_genomes.sh"
# One whole line of a tar call, with its line continuation and its newline.
MODE_LINE = re.compile(r"^[ \t]*(--mode=\S+)[ \t]*\\[ \t]*\n", re.M)
STAND_INS = ("GUARD_A.fna", "GUARD_B.fna", "GUARD_C.fna")


def run(cmd: list[str], cwd: str, env: dict | None = None, mask: int | None = None) -> str:
    """Run cmd in cwd, under mask where one is given, and return its stdout. Raise on a non-zero exit."""
    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True,
                          preexec_fn=(lambda: os.umask(mask)) if mask is not None else None)
    if proc.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} exited {proc.returncode} in {cwd}:\n{proc.stdout}{proc.stderr}")
    return proc.stdout


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def member_modes(path: str) -> set[int]:
    with tarfile.open(path) as tf:
        return {m.mode for m in tf.getmembers() if m.isfile()}


def without_mode(clone: str, script: str) -> str:
    """Write a copy of script without its --mode line beside it, untracked, and return its path."""
    with open(os.path.join(clone, script), encoding="utf-8") as fh:
        text = fh.read()
    stripped, n = MODE_LINE.subn("", text)
    if n != 1:
        raise AssertionError(f"{script} holds {n} --mode lines, expected 1")
    copy = script.replace(".sh", "_guard_nomode.sh")
    with open(os.path.join(clone, copy), "w", encoding="utf-8") as fh:
        fh.write(stripped)
    return copy


def pack(clone: str, script: str, home: str, name: str, release: str) -> str:
    """Run one packaging script in clone with HOME set to home, and return the path of its archive."""
    os.makedirs(home)
    run(["bash", script], cwd=clone, env=dict(os.environ, HOME=home))
    archive = os.path.join(home, f"lactotypedb_zenodo_deposit_{release}", f"lactotypedb-{release}-{name}.tar.gz")
    if not os.path.isfile(archive):
        raise AssertionError(f"{script} wrote no {archive}")
    return archive


def stage_stand_ins(clone: str, mask: int) -> None:
    """Write three stand-in genome files under mask and make staging.csv of the clone list them alone."""
    staging = os.path.join(clone, os.path.relpath(os.path.join(ROOT, version.OUTPUT_ROOT), ROOT), "tables", "staging.csv")
    # The table that is rewritten is the clone's copy. A path outside the clone would be a deposited file.
    if os.path.commonpath([os.path.realpath(clone), os.path.realpath(staging)]) != os.path.realpath(clone):
        raise AssertionError(f"{staging} lies outside the clone {clone}")
    with open(staging, newline="", encoding="utf-8") as fh:
        header = csv.DictReader(fh).fieldnames
    for column in ("kind", "path", "sha256"):
        if column not in header:
            raise AssertionError(f"staging.csv has no column {column}")
    rows = []
    previous = os.umask(mask)
    try:
        os.makedirs(os.path.join(clone, "data", "genomes"), exist_ok=True)
        for i, name in enumerate(STAND_INS):
            path = os.path.join("data", "genomes", name)
            with open(os.path.join(clone, path), "w", encoding="ascii") as fh:
                fh.write(f">stand_in_{i}\n{'ACGT' * (8 + i)}\n")
            rows.append(dict.fromkeys(header, "") | {"kind": "genome", "path": path,
                                                     "sha256": sha256_file(os.path.join(clone, path))})
        with open(staging, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=header, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    finally:
        os.umask(previous)


def main() -> int:
    if shutil.which("git") is None:
        print("  SKIP  guard_package_modes: git is not on PATH, and the packaging scripts need it")
        return 0
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True, text=True)
    if top.returncode != 0 or os.path.realpath(top.stdout.strip()) != os.path.realpath(ROOT):
        print("  SKIP  guard_package_modes: this tree is not a git checkout, and the packaging scripts need one")
        return 0
    # The guard packs clones of HEAD, so a packaging script that differs from HEAD would go untested.
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", SOURCE_SCRIPT, GENOME_SCRIPT], cwd=ROOT).returncode != 0:
        print(f"  FAIL  {SOURCE_SCRIPT} or {GENOME_SCRIPT} differs from HEAD. This guard packs clones of HEAD: "
              "commit the scripts, then run it again.", file=sys.stderr)
        return 1

    options = {}
    for script in (SOURCE_SCRIPT, GENOME_SCRIPT):
        with open(os.path.join(ROOT, script), encoding="utf-8") as fh:
            options[script] = MODE_LINE.findall(fh.read())
    if any(len(found) != 1 for found in options.values()) or len({found[0] for found in options.values() if found}) != 1:
        print(f"  FAIL  the two packaging scripts do not carry one and the same --mode option: {options}", file=sys.stderr)
        return 1
    print(f"  PASS  both packaging scripts carry {options[SOURCE_SCRIPT][0]}")

    with open(os.path.join(ROOT, "CITATION.cff"), encoding="utf-8") as fh:
        release = re.search(r"^version: *(\S+)", fh.read(), re.M).group(1)
    tmp = tempfile.mkdtemp(prefix="ltdb_guard_modes_")
    atexit.register(shutil.rmtree, tmp, True)

    shas: dict[tuple[str, str], dict[int, str]] = {}
    modes: dict[tuple[str, str], set[int]] = {}
    checkout_bits = {}
    for mask in MASKS:
        clone = os.path.join(tmp, f"clone_{mask:03o}")
        run(["git", "clone", "--quiet", "--no-hardlinks", ROOT, clone], cwd=tmp, mask=mask)
        checkout_bits[mask] = os.stat(os.path.join(clone, "README.md")).st_mode & 0o777
        scripts = {("source", "with --mode"): SOURCE_SCRIPT, ("source", "without --mode"): without_mode(clone, SOURCE_SCRIPT)}
        for key, script in scripts.items():
            archive = pack(clone, script, os.path.join(tmp, f"home_{mask:03o}_source_{key[1].split()[0]}"), "source", release)
            shas.setdefault(key, {})[mask] = sha256_file(archive)
            modes.setdefault(key, set()).update(member_modes(archive))
        # The stand-ins rewrite a tracked file, so they are staged after the source archive is packed.
        stage_stand_ins(clone, mask)
        scripts = {("genomes", "with --mode"): GENOME_SCRIPT, ("genomes", "without --mode"): without_mode(clone, GENOME_SCRIPT)}
        for key, script in scripts.items():
            archive = pack(clone, script, os.path.join(tmp, f"home_{mask:03o}_genomes_{key[1].split()[0]}"), "genomes", release)
            shas.setdefault(key, {})[mask] = sha256_file(archive)
            modes.setdefault(key, set()).update(member_modes(archive))

    shown = ", ".join(f"{bits:03o} under umask {mask:03o}" for mask, bits in checkout_bits.items())
    if len(set(checkout_bits.values())) != len(MASKS):
        print(f"  FAIL  the checkouts do not differ in permission bits (README.md is {shown}), so the masks test nothing",
              file=sys.stderr)
        return 1
    print(f"  PASS  the checkouts differ in permission bits: README.md is {shown}")

    failed = False
    for name in ("source", "genomes"):
        key = (name, "with --mode")
        one_sha = len(set(shas[key].values())) == 1
        allowed = modes[key] <= {0o644, 0o755}
        bits = sorted(f"{m:03o}" for m in modes[key])
        if one_sha and allowed:
            print(f"  PASS  {name} archive: one sha256 under both masks ({shas[key][MASKS[0]][:16]}), member bits {bits}")
        else:
            failed = True
            print(f"  FAIL  {name} archive depends on the mask: sha256 {sorted(set(shas[key].values()))}, member bits {bits}",
                  file=sys.stderr)
    for name in ("source", "genomes"):
        key = (name, "without --mode")
        bits = sorted(f"{m:03o}" for m in modes[key])
        if len(set(shas[key].values())) == len(MASKS):
            print(f"  FAIL  {name} archive packed without --mode differs between the masks, as it must: member bits {bits}")
        else:
            failed = True
            print(f"  FAIL  {name} archive packed without --mode is the same under both masks, so this guard cannot "
                  "show the defect it guards against", file=sys.stderr)
    if failed:
        return 1
    print("guard_package_modes: one archive per commit under both masks, and the mask shown to matter without --mode.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
