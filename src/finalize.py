#!/usr/bin/env python3
"""Write the locked-run manifest: the accession date, its source hashes, and the output
hashes, all in one place, so the run is auditable and the "locked date" is written down
(not hard-coded). RUN.json is a run log, not a data table; it is the correct home for the
date. The tables and FASTA carry no date, so they stay byte-reproducible (no wall-clock
time in a deposited artefact).
"""

from __future__ import annotations

import json
import os
import sys

import lib
import snapshot


def main() -> int:
    cur = snapshot.load_current()
    outputs: dict[str, str] = {}
    for fn in lib.stable_sorted(os.listdir(snapshot.TABLES)):
        if fn.endswith(".csv"):
            outputs[f"tables/{fn}"] = lib.sha256_file(f"{snapshot.TABLES}/{fn}")
    for extra in ("lactotypedb.fasta", snapshot.CHANGELOG_NAME, "deliverables_summary.csv"):
        p = f"{snapshot.OUT}/{extra}"
        if os.path.exists(p):
            outputs[extra] = lib.sha256_file(p)
    # The fallback's FASTAs and its README (src/fallback.py). Walked with a sorted directory
    # iteration at every level, because readdir order changes when files are rewritten and this
    # dict reaches a deposited artefact.
    regions = f"{snapshot.OUT}/regions"
    if os.path.isdir(regions):
        for root in [regions] + [f"{regions}/{d}" for d in lib.stable_sorted(os.listdir(regions))
                                 if os.path.isdir(f"{regions}/{d}")]:
            for fn in lib.stable_sorted(os.listdir(root)):
                p = f"{root}/{fn}"
                if os.path.isfile(p) and (fn.endswith(".fasta") or fn.endswith(".md")):
                    outputs[os.path.relpath(p, snapshot.OUT)] = lib.sha256_file(p)

    run = {
        "locked_snapshot_date": cur["snapshot_date"],
        "sources": cur["sources"],
        "outputs": outputs,
    }
    p = f"{snapshot.OUT}/RUN.json"
    os.makedirs(snapshot.OUT, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(run, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"\nlocked run: snapshot {cur['snapshot_date']}")
    for name, s in sorted(cur["sources"].items()):
        print(f"  source  {name:<12} {s['date']}  {s['sha256'][:16]}")
    for name, h in outputs.items():
        print(f"  output  {name:<28} {h[:16]}")
    print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
