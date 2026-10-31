#!/usr/bin/env python3
"""Prove the ribotyper per-copy filter is non-vacuous. Standalone, build-only.

    python3 validation/guard_ribotyper.py

The per-copy policy admits a 16S copy only if it passes ribotyper
as bacterial SSU rRNA with no disqualifying feature. In a build, every eligible copy passed,
so the filter was never observed to reject anything: a check that only ever passes verifies
that the tool ran, not that it discriminates. This guard runs the exact
function the pipeline uses (`operons.ribotyper`) on a genuine type-strain 16S (must be
classified SSU.Bacteria and PASS) and on a sequence that is not rRNA (which does not pass), and so
demonstrates the filter going to FAIL.
"""

from __future__ import annotations

import atexit
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lib  # noqa: E402
import operons  # noqa: E402

# A real bacterial 16S, drawn from an acquired snapshot at runtime (below), and a decoy that
# is the right length but not an rRNA: a repetitive sequence carries no rRNA model signal.
DECOY = ("ATGC" * 400)[:1500]


def _a_real_16s() -> tuple[str, str]:
    for cand in sorted(
        p for d in os.listdir("data/inputs/frozen")
        if os.path.isdir(f"data/inputs/frozen/{d}")
        for p in [f"data/inputs/frozen/{d}/lpsn_16s/lpsn_16s.fasta"]
        if os.path.exists(p)
    ):
        for head, seq in lib.read_fasta(cand):
            if 1400 <= len(seq) <= 1600:
                return head.split()[0], seq.upper()
    raise SystemExit("no acquired 16S fasta found to draw a real sequence from")


def main() -> int:
    lib.assert_deterministic_env()
    acc, good = _a_real_16s()
    work = tempfile.mkdtemp(prefix="ltdb_guard_rt_")
    atexit.register(shutil.rmtree, work, True)
    seqs = {lib.sha256_seq(good): good, lib.sha256_seq(DECOY): DECOY}
    verdicts = operons.ribotyper(seqs, work)

    g = verdicts[lib.sha256_seq(good)]
    if g != ("SSU.Bacteria",) + (g[1],) or g[1] != "PASS" or g[0] != "SSU.Bacteria":
        raise AssertionError(f"a real type-strain 16S ({acc}) did not pass ribotyper: {g}")
    print(f"  PASS  a real type-strain 16S ({acc}) is classified {g[0]} / {g[1]}")

    b = verdicts[lib.sha256_seq(DECOY)]
    passes_as_bac = (b[0] == "SSU.Bacteria" and b[1] == "PASS")
    if passes_as_bac:
        raise AssertionError(
            f"a non-rRNA decoy passed as SSU.Bacteria/PASS: {b}. The ribotyper filter is "
            f"vacuous: it would admit anything the length/ambiguity filter let through."
        )
    print(f"  FAIL  a non-rRNA decoy is rejected by ribotyper: class={b[0]!r} verdict={b[1]!r}")
    print("guard_ribotyper: the per-copy ribotyper filter passes real 16S and rejects a decoy.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
