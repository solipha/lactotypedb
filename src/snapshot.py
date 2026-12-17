#!/usr/bin/env python3
"""The single definition of where the frozen inputs and the outputs live.

**No date is hard-coded anywhere in this tree.** The acquisition step stamps the date it
actually fetched each source (the *accession date*, read from the clock at fetch time,
which is legitimate provenance, not a wall-clock column inside a reproducible artefact)
into `data/inputs/frozen/CURRENT.json`. Every downstream stage reads that pointer to learn
which dated snapshot to consume. Editing the date is therefore a data operation (re-run
`acquire`), never a code edit.

`OUT` follows the active snapshot, taking `outputs/<version>` for a release snapshot and `outputs/<date>`
for an update, so a live update never overwrites a deposited release.

The bytes behind each source are verified before any consumer reads them. The sha256 the pointer
recorded is compared against one recomputed from the file on disk.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass

import lib
import version

FROZEN_ROOT = "data/inputs/frozen"
CURRENT = f"{FROZEN_ROOT}/CURRENT.json"

def _current_date() -> str | None:
    """The active snapshot date from CURRENT.json, or None before any acquire/checkout."""
    try:
        with open(CURRENT, encoding="utf-8") as fh:
            return json.load(fh).get("snapshot_date")
    except (OSError, ValueError):
        return None


# The output root follows the active snapshot: outputs/<version> for a release snapshot,
# outputs/<date> for an update (see version.output_root). Resolved once per process; run.sh runs
# each stage as its own process after acquire/checkout writes CURRENT.json, so every stage that
# imports snapshot sees the same, correct root.
BUILD_ID = version.build_id(_current_date())
OUT = version.output_root(_current_date())
TABLES = f"{OUT}/tables"

# The changelog is named for the build (version for a release, date for an update) and diffs
# against the previous release, resolved from version.RELEASES (see previous_release()).
CHANGELOG_NAME = f"changelog_{BUILD_ID}.csv"

# The acquirable sources, and where each dated snapshot places its file.
_LAYOUT = {
    "lpsn":       ("lpsn", "lpsn_raw.json"),
    "assembly":   ("ncbi_assembly", "assembly_raw.json"),
    "nucleotide": ("lpsn_16s", "lpsn_16s.fasta"),
    "refseq_nr":  ("refseq_nr", "refseq_nr_16s.fasta"),
    "insdc_16s":  ("insdc_16s", "insdc_16s.fasta"),  # tier-4: type-strain 16S from INSDC
    "ncbi_ani":   ("ncbi_ani", "ani_report_scoped.tsv"),  # NCBI's ANI of each assembly to its closest type genome
    "pgap":       ("pgap", "pgap.tar"),              # frozen PGAP rRNA: a deterministic tar of per-accession files
}


@dataclass(frozen=True)
class Source:
    name: str
    date: str
    path: str
    sha256: str


def rel_path(source: str, date: str) -> str:
    sub, fn = _LAYOUT[source]
    return f"{FROZEN_ROOT}/{date}/{sub}/{fn}"


def load_current() -> dict:
    if not os.path.exists(CURRENT):
        raise lib.LactoError(
            f"{CURRENT} is absent. The accession date is a pipeline output, not a literal: "
            f"run `bash src/run.sh acquire ...` first, which writes it."
        )
    with open(CURRENT, encoding="utf-8") as fh:
        return json.load(fh)


def write_source(source: str, date: str, path: str) -> None:
    """Record one acquired source under today's snapshot date. Merges into CURRENT.json.

    Called by acquire only. Hashes the bytes on disk; a later reader re-verifies.
    """
    if source not in _LAYOUT:
        raise lib.LactoError(f"unknown source {source!r}; known: {sorted(_LAYOUT)}")
    cur = load_current() if os.path.exists(CURRENT) else {"snapshot_date": date, "sources": {}}
    cur["snapshot_date"] = date  # the most recent acquisition sets the run's date
    cur["sources"][source] = {
        "date": date,
        "path": path,
        "sha256": lib.sha256_file(path),
    }
    os.makedirs(os.path.dirname(CURRENT), exist_ok=True)
    with open(CURRENT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cur, fh, indent=2, sort_keys=True)
        fh.write("\n")


def source(name: str) -> Source:
    """Resolve an acquired source, verifying its bytes against the recorded sha256."""
    cur = load_current()
    s = cur["sources"].get(name)
    if s is None:
        raise lib.LactoError(
            f"source {name!r} is not in {CURRENT}. Acquired sources: {sorted(cur['sources'])}. "
            f"Run the matching `acquire` step."
        )
    if not os.path.exists(s["path"]):
        raise lib.LactoError(f"{name}: {s['path']} recorded in CURRENT.json is missing on disk")
    got = lib.sha256_file(s["path"])
    if got != s["sha256"]:
        raise lib.LactoError(
            f"{name}: {s['path']} sha256 {got[:16]} != {s['sha256'][:16]} recorded at fetch. "
            f"The snapshot changed under the pointer; re-acquire."
        )
    return Source(name, s["date"], s["path"], s["sha256"])


def path(name: str) -> str:
    return source(name).path


def snapshot_date() -> str:
    return load_current()["snapshot_date"]


def optional(name: str) -> Source | None:
    """A source that may not have been acquired (e.g. refseq_nr, the tier-3 net)."""
    cur = load_current()
    return source(name) if name in cur["sources"] else None


def previous_release() -> Source | None:
    """The changelog baseline, or None. Resolved from version.RELEASES (version.baseline_release), so
    a release diffs against the release before it, an update diffs against the most recent release,
    and a build of the first release has no baseline (every code is new). The baseline FASTA is verified
    against the sha256 that release's own RUN.json recorded, recomputed from the bytes. `Source.name`
    carries the prior release tag."""
    base = version.baseline_release(snapshot_date())
    if base is None:
        return None
    ver, snap = base
    root = version.EARLIER_RELEASE_ROOT.get(ver, f"outputs/{ver}")
    fasta = f"{root}/lactotypedb.fasta"
    manifest = f"{root}/RUN.json"
    if not os.path.exists(fasta) or not os.path.exists(manifest):
        raise lib.LactoError(
            f"changelog baseline for release {ver} is missing: need {fasta} and {manifest}")
    recorded = json.load(open(manifest, encoding="utf-8"))["outputs"].get("lactotypedb.fasta")
    got = lib.sha256_file(fasta)
    if got != recorded:
        raise lib.LactoError(
            f"changelog baseline {fasta} sha256 {got[:16]} != {str(recorded)[:16]} in {manifest}; "
            f"the release FASTA changed under its manifest.")
    return Source(ver, snap, fasta, recorded)


def checkout(date: str) -> None:
    """Point CURRENT.json at a dated snapshot on disk, so `run.sh pipeline frozen <date>` builds from it without any
    network. Every source has to be there, and every file has to have the sha256 its manifest.json recorded at the
    fetch, so a snapshot whose fetch broke off, or with a file that changed since, stops here."""
    found: dict[str, dict] = {}
    for name in _LAYOUT:
        p = rel_path(name, date)
        folder = os.path.dirname(p)
        if name == "ncbi_ani" and date == version.RELEASES["v1.1.0"] and not os.path.exists(p):
            continue  # v1.1.0 did not use this source
        if not os.path.exists(p) or not os.path.exists(f"{folder}/manifest.json"):
            raise lib.LactoError(
                f"snapshot {date} has no {name} in {folder}, so its fetch did not end or it is not here. Snapshots here: "
                f"{lib.stable_sorted(d for d in os.listdir(FROZEN_ROOT) if os.path.isdir(os.path.join(FROZEN_ROOT, d)))}")
        with open(f"{folder}/manifest.json", encoding="utf-8") as fh:
            at_fetch = {f["path"]: f["sha256"] for f in json.load(fh)["files"]}
        for fn, sha in at_fetch.items():
            if not os.path.exists(f"{folder}/{fn}") or lib.sha256_file(f"{folder}/{fn}") != sha:
                raise lib.LactoError(f"{folder}/{fn} is missing or is not the file that was fetched (manifest.json)")
        found[name] = {"date": date, "path": p, "sha256": at_fetch[os.path.basename(p)]}
    cur = {"snapshot_date": date, "sources": found}
    os.makedirs(os.path.dirname(CURRENT), exist_ok=True)
    with open(CURRENT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cur, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"checked out snapshot {date}: {sorted(found)}")


def materialize_pgap(dest: str = "data/pgap") -> int:
    """Extract the active snapshot's frozen PGAP tarball into `dest` so operons can read the
    per-accession rRNA files. Returns the count extracted, or 0 if this snapshot froze no PGAP
    (older snapshots predate the freeze). PGAP is read from the frozen snapshot here, never
    the network: the frozen/live boundary is `acquire`, which fetches and freezes it. optional()
    re-verifies the tarball's sha256 against CURRENT.json before extraction."""
    src = optional("pgap")
    if src is None:
        return 0
    import tarfile
    os.makedirs(dest, exist_ok=True)
    with tarfile.open(src.path) as tf:
        members = [m for m in tf.getmembers() if m.isfile()]
        # operons reads every file of the folder, so a file of another snapshot must not stay in it.
        for fn in set(os.listdir(dest)) - {os.path.basename(m.name) for m in members}:
            if fn.endswith(".rna.fna.gz"):
                os.remove(os.path.join(dest, fn))
        tf.extractall(dest, members=members, filter="data")
    return len(members)


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 3 and sys.argv[1] == "checkout":
        checkout(sys.argv[2] or snapshot_date())      # without a date, the snapshot CURRENT.json names
    else:
        print(f"snapshot: {snapshot_date()}")
        for n, s in sorted(load_current().get("sources", {}).items()):
            print(f"  {n:<12} {s['date']}  {s['sha256'][:16]}  {s['path']}")

