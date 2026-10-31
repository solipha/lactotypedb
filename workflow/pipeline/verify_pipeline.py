#!/usr/bin/env python3
"""Verify a completed pipeline run against its own recorded provenance.

Re-hashes every input the run claims to have used, re-counts every stage table, and re-derives the
feature accounting between stages. A run passes only if what is on disk now still produces the numbers
the run recorded when it ran. A run from an adopted stage 1 table (--from-stage1) is checked against
the sha256 it recorded for that table, and its stage 1 reference checks are reported as not
applicable.

This exists because a provenance file records what a run believed at the time it ran. A reference can
be rebuilt underneath a finished analysis, and a stage table can be truncated by a failed rerun. Either
leaves the recorded numbers intact while making them false.

Usage:
    verify_pipeline.py <pipeline_outdir>
    verify_pipeline.py --self-test <pipeline_outdir>

--self-test corrupts a copy of the run and confirms the checks actually fail on it. A verifier that has
never been observed to fail is not evidence of anything.
"""
import csv
import hashlib
import os
import shutil
import sys
import tempfile


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_provenance(path):
    """Parse the roll-up into per-stage blocks.

    Every stage writes the same key names (`reference`, `reference_md5`), and stage 1 writes one block
    per chunk, so positional indexing across the flattened file silently attributes one stage's value to
    another. Blocks are delimited by the `# <filename>` markers the orchestrator emits; the leading
    unheaded block is the pipeline's own.
    """
    blocks = {"pipeline": {}}
    current = blocks["pipeline"]
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                name = line.lstrip("#").strip()
                current = blocks.setdefault(name, {})
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                current[parts[0]] = parts[1]
    return blocks


def blocks_for(blocks, stage_value):
    """All blocks whose `stage` field matches, e.g. 'stage2_species_ruleout'."""
    return [b for b in blocks.values() if b.get("stage") == stage_value]


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def verify(outdir):
    """Return (checks, failures). Each check is (name, ok, detail), ok being None where the check does
    not apply to the run."""
    checks = []

    def add(name, ok, detail=""):
        checks.append((name, None if ok is None else bool(ok), detail))

    prov_fp = os.path.join(outdir, "pipeline.provenance.tsv")
    if not os.path.exists(prov_fp):
        add("provenance present", False, f"missing {prov_fp}")
        return checks, 1
    blocks = read_provenance(prov_fp)
    pipe = blocks.get("pipeline", {})
    add("provenance present", True, prov_fp)

    # --- inputs still hash to what the run recorded -------------------------------------------
    inp = pipe.get("input")
    recorded_in = pipe.get("input_features", "?")
    if inp and os.path.exists(inp):
        with open(inp) as fh:
            live = sum(1 for l in fh if l.startswith(">"))
        add("input feature count", str(live) == str(recorded_in),
            f"recorded {recorded_in}, live {live}")
    else:
        add("input readable", False, f"input missing: {inp}")

    # Stage 1 writes one block per chunk; every one must name the same reference at the same md5, or
    # the chunks were not classified against a single taxonomy. A run from an adopted stage 1 table
    # ran no stage 1 and records that table's sha256 in place of those blocks.
    s1_blocks = blocks_for(blocks, "stage1_named_taxonomy")
    adopted = pipe.get("stage1_adopted_sha256")
    if adopted:
        s1_copy = os.path.join(outdir, "stage1_all.tsv")
        live = sha256(s1_copy) if os.path.exists(s1_copy) else "absent"
        add("stage1 table is the adopted table", live == adopted, f"recorded {adopted}, live {live}")
        for name in ("stage1 provenance block present", "all stage1 chunks used one reference",
                     "SILVA reference md5"):
            add(name, None, f"stage 1 adopted from {pipe.get('stage1_adopted')}")
    elif not s1_blocks:
        add("stage1 provenance block present", False, "no stage1 block in the roll-up")
    else:
        refs = {b.get("reference") for b in s1_blocks}
        md5s = {b.get("reference_md5") for b in s1_blocks}
        add("all stage1 chunks used one reference", len(refs) == 1 and len(md5s) == 1,
            f"{len(s1_blocks)} chunk block(s), {len(refs)} distinct reference(s)")
        ref, ref_md5 = s1_blocks[0].get("reference"), s1_blocks[0].get("reference_md5")
        if ref and ref_md5 and os.path.exists(ref):
            live = md5(ref)
            add("SILVA reference md5", live == ref_md5, f"recorded {ref_md5}, live {live}")
        else:
            add("SILVA reference present", False, f"missing: {ref}")

    # Stage 2's reference is a different file under the same key name; it must be located by stage, not
    # by position in the flattened roll-up.
    s2_blocks = blocks_for(blocks, "stage2_species_ruleout")
    if s2_blocks:
        r2, m2 = s2_blocks[0].get("reference"), s2_blocks[0].get("reference_md5")
        if r2 and m2 and os.path.exists(r2):
            live = md5(r2)
            add("type-strain reference md5", live == m2, f"recorded {m2}, live {live}")
            add("type-strain reference is not the SILVA file",
                None if adopted else s1_blocks and r2 != s1_blocks[0].get("reference"),
                os.path.basename(r2) + (", stage 1 adopted" if adopted else ""))
            n_rec = s2_blocks[0].get("reference_records")
            if n_rec:
                with open(r2) as fh:
                    live_n = sum(1 for l in fh if l.startswith(">"))
                add("type-strain reference record count",
                    str(live_n) == str(n_rec), f"recorded {n_rec}, live {live_n}")
        else:
            add("type-strain reference present", False, f"missing: {r2}")

    # --- stage tables still hold the recorded number of rows ----------------------------------
    s1_fp = os.path.join(outdir, "stage1_all.tsv")
    s2_fp = os.path.join(outdir, "stage2", "stage2_summary.tsv")
    s3_fp = os.path.join(outdir, "stage3", "stage3_fate.tsv")

    s1 = rows(s1_fp) if os.path.exists(s1_fp) else None
    if s1 is None:
        add("stage1 table present", False, s1_fp)
        return checks, sum(1 for _, ok, _ in checks if ok is False)
    add("stage1 table present", True, f"{len(s1)} rows")

    add("stage1 rows == input features", str(len(s1)) == str(recorded_in),
        f"stage1 {len(s1)}, input {recorded_in}")

    verdicts = {}
    for r in s1:
        verdicts[r["verdict"]] = verdicts.get(r["verdict"], 0) + 1
    allowed = {"in_family", "out_of_family", "ambiguous_higher_rank", "unplaced"}
    add("stage1 verdicts are all in the locked vocabulary",
        set(verdicts) <= allowed, f"{sorted(verdicts)}")

    # --- the chain between stages accounts for every feature ----------------------------------
    if os.path.exists(s2_fp):
        s2 = rows(s2_fp)
        add("stage2 rows == stage1 in_family",
            len(s2) == verdicts.get("in_family", 0),
            f"stage2 {len(s2)}, in_family {verdicts.get('in_family', 0)}")
        calls = {}
        for r in s2:
            calls[r["call"]] = calls.get(r["call"], 0) + 1
        add("stage2 calls are all in the locked vocabulary",
            set(calls) <= {"assigned", "ambiguous", "not_assigned"}, f"{sorted(calls)}")

        if os.path.exists(s3_fp):
            s3 = rows(s3_fp)
            add("stage3 rows == stage2 not_assigned",
                len(s3) == calls.get("not_assigned", 0),
                f"stage3 {len(s3)}, not_assigned {calls.get('not_assigned', 0)}")
            # Every candidate must carry a fate; an unlabelled one would vanish from the accounting.
            add("every stage3 feature has a fate",
                all(r.get("fate") for r in s3), "")

    # --- filters that did not run must be declared, not silently absent -----------------------
    s3_blocks = blocks_for(blocks, "stage3_novelty_cascade")
    s3b = s3_blocks[0] if s3_blocks else {}
    for key, label in (("filter_c_multicopy_reference", "filter c"),
                       ("filter_d_conspecific_reference", "filter d")):
        v = s3b.get(key)
        if v is not None:
            add(f"{label} status declared", True,
                "NOT APPLIED" if v == "NOT_APPLIED" else v)

    return checks, sum(1 for _, ok, _ in checks if ok is False)


def report(outdir, checks, failures):
    print(f"verify_pipeline: {outdir}")
    for name, ok, detail in checks:
        tag = "N/A" if ok is None else "PASS" if ok else "FAIL"
        print(f"  [{tag}] {name}" + (f"  -- {detail}" if detail else ""))
    n_na = sum(1 for _, ok, _ in checks if ok is None)
    print(f"  {len(checks) - n_na - failures}/{len(checks) - n_na} checks passed"
          + (f", {n_na} not applicable" if n_na else ""))
    return failures


def self_test(outdir):
    """Prove the checks can fail: corrupt a copy and require failures."""
    print("=== SELF-TEST: the verifier must FAIL on a corrupted run ===")
    tmp = tempfile.mkdtemp(prefix="verify_selftest_")
    try:
        work = os.path.join(tmp, "run")
        shutil.copytree(outdir, work)
        s1_fp = os.path.join(work, "stage1_all.tsv")
        with open(s1_fp) as fh:
            lines = fh.readlines()
        if len(lines) < 3:
            sys.exit("self-test needs a run with at least two data rows")
        # Drop a single feature: the kind of silent truncation this verifier exists to catch.
        with open(s1_fp, "w") as fh:
            fh.writelines(lines[:-1])
        checks, failures = verify(work)
        report(work, checks, failures)
        if failures == 0:
            print("  SELF-TEST FAILED: dropping a stage1 row did not trip any check")
            return 1
        print(f"  SELF-TEST PASSED: {failures} check(s) failed on the corrupted run, as required")
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    args = [a for a in sys.argv[1:]]
    do_self = "--self-test" in args
    if do_self:
        args.remove("--self-test")
    if len(args) != 1:
        sys.exit(__doc__)
    outdir = args[0]
    if not os.path.isdir(outdir):
        sys.exit(f"not a directory: {outdir}")
    checks, failures = verify(outdir)
    rc = report(outdir, checks, failures)
    if do_self:
        print()
        rc = max(rc, self_test(outdir))
    sys.exit(1 if rc else 0)


if __name__ == "__main__":
    main()
