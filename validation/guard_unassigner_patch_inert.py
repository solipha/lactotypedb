#!/usr/bin/env python
"""Whether the Unassigner patch changes any rule-out call under the pinned VSEARCH.

The patch exists because VSEARCH v2.30.1 (upstream regression #618) serialises corrupt
`qrow`/`trow` alignment rows, which upstream Unassigner reads as sound at every call site that does
not crash on them. Upstream fixed #618 in v2.30.5 and this build pins v2.31.0, so the condition the
patch defends against does not arise here. That is a claim about behaviour, and this guard is what
turns it into a measurement.

The guard builds two trees from the pinned commit, one pristine and one patched, runs `unassign`
from each over the same queries against the same reference, and requires the two outputs to be
byte-identical. Both query geometries the article reports are exercised: the full-length
type-strain sequences, and V3-V4 fragments against the full-length reference, which is the shape
the food survey passes.

Capable of FAIL in both directions. The byte comparison against `workflow/env/tool_bytes.tsv`
requires the stock tree to differ from the recorded patched hashes and the patched tree to match
them, so a run in which the patch silently failed to apply reports FAIL rather than a vacuous
agreement between two identical trees. Under a VSEARCH carrying #618 the output comparison itself
goes to FAIL, which is the result the patch was written for.

    conda activate ltdb_classifier
    python validation/guard_unassigner_patch_inert.py

TOOLS_DIR overrides where the pinned checkout is read from. Where no checkout is present the
upstream repository is cloned, so this needs either a local checkout or network access.
"""
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

REPO = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = REPO / "workflow" / "env" / "tool_bytes.tsv"
PATCH = REPO / "workflow" / "patches" / "unassigner_1.1.1_installed.patch"
REFERENCE = REPO / "outputs" / "classifier" / "db" / "unassigner_species.fasta"
UPSTREAM = "https://github.com/PennChopMicrobiomeProgram/unassigner"

# The claim is conditional on this version and on nothing else. A run under any other VSEARCH
# measures a different question, so the guard stops rather than reporting a result about it.
VSEARCH_PIN = "2.31.0"

# Query sets, as (label, path). Full length is the article's type-strain set. V3-V4 is the region
# the worked example is sequenced at, and a fragment against a full-length reference takes a
# different branch inside the tool than a full-length query does.
QUERY_SETS = [
    ("full-length", REFERENCE),
    ("V3-V4", REPO / "outputs" / "classifier" / "regions" / "V3-V4.fasta"),
]

N_PASS = 0
FAILURES = []


def check(label, ok, detail=""):
    global N_PASS
    if ok:
        N_PASS += 1
        print(f"  PASS  {label}")
    else:
        FAILURES.append(label)
        print(f"  FAIL  {label}" + (f"\n        {detail}" if detail else ""))


def sha256(path):
    return subprocess.run(["sha256sum", str(path)], capture_output=True, text=True,
                          check=True).stdout.split()[0]


def manifest_rows():
    """(commit, relative path, expected sha256, state) for each unassigner row."""
    rows = []
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        tool, commit, path, want, state = line.split("\t")
        if tool == "unassigner":
            rows.append((commit, path, want, state))
    if not rows:
        sys.exit(f"FATAL: {MANIFEST} holds no unassigner rows, so this guard would pass vacuously")
    return rows


def env_bin():
    """The bin directory of the interpreter running this guard.

    vsearch is resolved here before PATH, because a guard invoked as
    `<env>/bin/python validation/...` without an activated environment finds no vsearch on PATH
    while the pinned one sits beside the interpreter. The tool shells out to vsearch itself, so
    this directory is also prepended to the child's PATH.
    """
    return pathlib.Path(sys.executable).resolve().parent


def vsearch_path():
    local = env_bin() / "vsearch"
    if local.is_file():
        return str(local)
    found = shutil.which("vsearch")
    if not found:
        sys.exit("FATAL: vsearch is neither beside this interpreter nor on PATH. "
                 "Activate the ltdb_classifier environment.")
    return found


def vsearch_version():
    res = subprocess.run([vsearch_path(), "--version"], capture_output=True, text=True)
    for token in (res.stderr + " " + res.stdout).replace(",", " ").split():
        if token.startswith("v2."):
            return token[1:].split("_")[0]
    return "unknown"


def build_tree(dest, source, commit, patch=None):
    """Extract the pinned commit into dest, optionally applying patch. Copy, never symlink."""
    dest.mkdir(parents=True, exist_ok=True)
    archive = subprocess.run(["git", "-C", str(source), "archive", commit],
                             capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=archive, check=True)
    if patch is not None:
        subprocess.run(["git", "-C", str(dest), "init", "-q"], check=False)
        subprocess.run(["git", "-C", str(dest), "apply", str(patch)], check=True)


def run_unassign(tree, queries, reference, outdir):
    """One `unassign` run with tree on sys.path; returns the output table's path.

    The import path is asserted inside the child, because an editable install elsewhere on
    sys.path silently wins and the run would then measure the installed tool twice.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    script = (
        "import os, pathlib, sys, unassigner\n"
        "mod = pathlib.Path(unassigner.__file__).resolve()\n"
        "want = pathlib.Path(os.environ['PYTHONPATH']).resolve()\n"
        "assert want in mod.parents, 'wrong tree on sys.path: %s' % mod\n"
        "from unassigner.command import main\n"
        "main([sys.argv[1], '--type_strain_fasta', sys.argv[2], '--output_dir', sys.argv[3]])\n"
    )
    env = dict(os.environ, PYTHONPATH=str(tree),
               PATH=os.pathsep.join([str(env_bin()), os.environ.get("PATH", "")]))
    subprocess.run([sys.executable, "-c", script, str(queries), str(reference), str(outdir)],
                   check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return outdir / "unassigner_output.tsv"


def main():
    print("guard_unassigner_patch_inert: does the patch change any call under the pinned VSEARCH?\n")

    got = vsearch_version()
    if got != VSEARCH_PIN:
        sys.exit(f"FATAL: this guard measures a claim about VSEARCH {VSEARCH_PIN}; found {got}.")
    print(f"  vsearch {got}, the pinned version this claim is about\n")

    rows = manifest_rows()
    commit = rows[0][0]
    source = pathlib.Path(os.environ.get("TOOLS_DIR", pathlib.Path.home() / "tools")) / "unassigner"
    work = pathlib.Path(tempfile.mkdtemp(prefix="unassigner_inert_"))
    try:
        if not (source / ".git").is_dir():
            source = work / "upstream"
            subprocess.run(["git", "clone", "-q", UPSTREAM, str(source)], check=True)

        stock, patched = work / "stock", work / "patched"
        build_tree(stock, source, commit)
        build_tree(patched, source, commit, patch=PATCH)

        print("the two trees are the shapes the installer produces")
        for _, path, want, state in rows:
            if state != "patched":
                continue
            check(f"stock {os.path.basename(path)} is not the patched bytes",
                  sha256(stock / path) != want)
            check(f"patched {os.path.basename(path)} matches tool_bytes.tsv",
                  sha256(patched / path) == want)

        # Each tree gets its own copy of the reference, because vsearch writes a .udb beside it.
        for tree in (stock, patched):
            shutil.copy(REFERENCE, tree / "ref.fasta")

        print("\nthe two builds classify the same queries against the same reference")
        for label, queries in QUERY_SETS:
            if not queries.exists():
                check(f"{label}: query set present", False, f"missing: {queries}")
                continue
            out = {}
            for name, tree in (("stock", stock), ("patched", patched)):
                out[name] = run_unassign(tree, queries, tree / "ref.fasta",
                                         work / f"out_{label}_{name}")
            same = out["stock"].read_bytes() == out["patched"].read_bytes()
            n = sum(1 for _ in out["patched"].open()) - 1
            check(f"{label}: {n} rows, stock and patched byte-identical", same,
                  f"stock {sha256(out['stock'])}\n        patched {sha256(out['patched'])}")
    finally:
        shutil.rmtree(work, ignore_errors=True)

    print("\n" + "=" * 78)
    if FAILURES:
        print(f"guard_unassigner_patch_inert: {len(FAILURES)} FAIL, {N_PASS} PASS")
        for f in FAILURES:
            print(f"  {f}")
        return 1
    print(f"guard_unassigner_patch_inert: {N_PASS} PASS")
    print(f"        The patch changes no rule-out call under vsearch {VSEARCH_PIN}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
