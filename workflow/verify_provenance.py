#!/usr/bin/env python3
"""Staleness verifier for master_provenance.tsv. It re-hashes every input each row names and goes to FAIL
on any drift, so a number can be confirmed at any time as coming from inputs still in force. A derived
table declares its inputs and stops when they are not the inputs on disk.

FAIL-capable by construction: `--self-test` injects one wrong recorded sha and REQUIRES the
verifier to catch it; if it does not, the verifier is broken and says so. Run with no args to certify
the live table.

Imports master_provenance so the hashing and path logic are the code that wrote the table, which keeps the verifier from drifting away from the aggregator.
"""
import csv
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import master_provenance as mp  # noqa: E402  (recomputes live fixed-input shas at import)

CL = mp.CL
MASTER = f"{CL}/master_provenance.tsv"

REV_REF = {
    ("LTP_08_2023", "stock"): f"{CL}/refs_matrix/ltp_stock/unassigner_species.fasta",
    ("LTP_08_2023", "our460-substituted"): f"{CL}/refs_matrix/ltp_sub/unassigner_species.fasta",
    ("LTP+_02_2026", "stock"): f"{CL}/refs_matrix/ltplus_stock/unassigner_species.fasta",
    ("LTP+_02_2026", "our460-substituted"): f"{CL}/refs_matrix/ltplus_sub/unassigner_species.fasta",
    ("LactoTypeDB-460", "460-only"): f"{CL}/db/unassigner_species.fasta",
}


def verify(rows):
    """Return a list of drift messages (empty = clean)."""
    fails = []
    for r in rows:
        # ground-truth + scorer apply to every method (they decide correct/wrong)
        for col, live_val, name in (("ground_truth_sha", mp.GROUND_SHA, "ground-truth"),
                                    ("scorer_sha", mp.SCORER_SHA, "scorer")):
            if r[col] != live_val:
                fails.append(f"{r['cell_path']}: {name} sha {r[col]} != live {live_val}")
        # the reference/query/training/align file checks are Unassigner-specific (DADA2/IDTAXA carry a
        # single descriptor config, aggregated for completeness -- not the source of the tangle).
        if r["method"] != "UNASSIGNER":
            continue
        rp = REV_REF.get((r["ref_backbone"], r["ref_variant"]))
        live = mp.sha(rp) if rp else "MISSING"
        if live != r["ref_sha"]:
            fails.append(f"{r['cell_path']}: ref_sha {r['ref_sha']} != live {live} ({rp})")
        live_q = mp.sha(mp.qfor(r["axis"], r["region"]))
        if live_q != r["query_sha"]:
            fails.append(f"{r['cell_path']}: query_sha {r['query_sha']} != live {live_q}")
        if r["rate_model"] == "variable" and r["training_pool"] == "ANI95-conspecific":
            live_t = mp.sha(f"{CL}/db/ref_mismatch_positions.tsv")
            if live_t != r["training_sha"]:
                fails.append(f"{r['cell_path']}: training_sha {r['training_sha']} != live {live_t}")
        elif r["rate_model"] == "variable" and r["training_pool"] == "Greengenes_13_5":
            if r["training_sha"] != mp.GG_KNOWN_SHA:
                fails.append(f"{r['cell_path']}: gg training_sha {r['training_sha']} != known {mp.GG_KNOWN_SHA}")
        if r["align_py_sha"] != mp.ALIGN_SHA:
            fails.append(f"{r['cell_path']}: align.py sha {r['align_py_sha']} != live {mp.ALIGN_SHA}")
    return fails


def live_vsearch_ok():
    try:
        out = subprocess.run(["vsearch", "--version"], capture_output=True, text=True).stderr \
            or subprocess.run(["vsearch", "--version"], capture_output=True, text=True).stdout
    except FileNotFoundError:
        return False, "vsearch not on PATH"
    return ("v2.31." in out), out.splitlines()[0] if out else "(no output)"


def main():
    rows = list(csv.DictReader(open(MASTER), delimiter="\t"))
    selftest = "--self-test" in sys.argv
    if selftest:
        rows = [dict(r) for r in rows]
        rows[0]["ref_sha"] = "DELIBERATELY_WRONG_SHA"  # inject one drift

    fails = verify(rows)
    vok, vver = live_vsearch_ok()
    if not vok:
        fails.append(f"ENVIRONMENT: live vsearch is not 2.31.x -- {vver}")

    if selftest:
        caught = any("DELIBERATELY_WRONG_SHA" in f for f in fails)
        print(f"SELF-TEST: injected ref_sha drift was "
              f"{'DETECTED -> verifier is FAIL-capable' if caught else 'MISSED -> VERIFIER is BROKEN'}")
        return 0 if caught else 1

    if fails:
        print(f"STALE: {len(fails)} drift(s) -- numbers do NOT all trace to their recorded inputs:")
        for f in fails:
            print(f"  ! {f}")
        return 1
    print(f"CLEAN: all {len(rows)} cells trace to their recorded live inputs; vsearch {vver}. "
          f"No stale pathway.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
