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

# The tables the build writes. A rebuild goes into the folder of the one before, so a table that an earlier
# version of the code wrote can still lie there.
TABLES = ("ani_between_type_strains", "ani_type_genome_pairs", "assemblies", "codes", "database_ledger", "fallback_pool",
          "fallback_regions", "genome_ledger", "operons", "qc_contaminated_genomes", "representative_genome",
          "representatives", "staging", "synonyms", "type_genome_ranking", "type_genomes")


def tables(folder: str) -> list[str]:
    """The file names of TABLES, where the folder holds these and no other CSV file."""
    want, got = {f"{t}.csv" for t in TABLES}, {f for f in os.listdir(folder) if f.endswith(".csv")}
    lib.require(not want - got, f"{folder} lacks {lib.stable_sorted(want - got)}: a step of the build did not run")
    lib.require(not got - want, f"{folder} holds {lib.stable_sorted(got - want)}, which this build does not write. "
                                f"Move them away and run `bash src/run.sh finalize`")
    return lib.stable_sorted(want)


def main() -> int:
    cur = snapshot.load_current()
    outputs = {f"tables/{fn}": lib.sha256_file(f"{snapshot.TABLES}/{fn}") for fn in tables(snapshot.TABLES)}
    for extra in ("lactotypedb.fasta", "type_strains.csv", "genomes.csv", "species_by_region.csv", "README.md",
                  snapshot.CHANGELOG_NAME):
        p = f"{snapshot.OUT}/{extra}"
        if not os.path.exists(p):
            raise lib.LactoError(f"{p} is absent: a step of the build did not run. `bash src/run.sh` lists the steps")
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
