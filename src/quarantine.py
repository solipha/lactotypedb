"""Single source of truth for genome quarantine: a genome whose 16S is
contaminated is dropped whole, rather than for the copy that gave it away alone.

`emit` runs the 16S taxonomy-coherence gate on every build and writes the quarantine list
(`qc_contaminated_genomes.csv`, with a non-vacuity check that stops the build: a known
E. coli 16S must be re-flagged). This module is the shared reader every genome consumer uses
so the one flag is honored everywhere:

  * the 16S reference (`emit` itself, which is the writer);
  * the stackebrandtcurves seed set (a contaminated genome must not anchor a calibration curve);
  * any genome-level measure that consumes the list -- a pair or genome touching a quarantined
    assembly is dropped.

Two rules that keep this correct:

  * Match on the numeric accession core, never the accession string. GCA and GCF are separate
    NCBI records of one assembly and share the contamination; quarantining the core drops both
    (dedupe on the numeric core, or every percentage inflates).
  * An absent quarantine file raises, rather than reading as an empty set. Absence of the gate is
    not "nothing is contaminated". Run `emit` first.

Fallback is per-species and lives in the consumers, not here: a species whose only genome is
quarantined abstains from the measure (no non-type proxy -- a proxy must not overrule the
type-strain measurement). Dropping is exactly what produces that abstention.

The accession-core rule is defined in `src/lib.py` (`lib.accession_core`). It is replicated
here so this shared gate can be imported from any package root
without pulling lib's heavy deps (pandas). `test_quarantine.py` asserts this copy agrees with
`lib.accession_core` across a battery, so the two provably cannot diverge; if they ever do, that
test goes to FAIL. Keep the pattern and the split identical to lib.
"""
from __future__ import annotations

import csv
import json
import os
import re

import version  # zero-dependency; safe to import without pulling lib/pandas

_ACCESSION_RE = re.compile(r"^GC[AF]_\d+\.\d+$")  # identical to lib.ACCESSION_RE


class AccessionError(ValueError):
    """An identifier that fails its own format is a bug, not a row to skip."""


def is_accession(s) -> bool:
    return isinstance(s, str) and bool(_ACCESSION_RE.match(s))


def accession_core(s: str) -> str:
    """Numeric core shared by the GCA and GCF records of one assembly
    (GCA_000014425.1 and GCF_000014425.1 -> '000014425'). Dedupe on the core, never the accession.
    Raises on a malformed id. Mirrors lib.accession_core; agreement is tested."""
    if not isinstance(s, str):
        raise AccessionError(f"accession is {type(s).__name__}, not str: {s!r}")
    if s.strip() != s:
        raise AccessionError(f"accession carries surrounding whitespace: {s!r}")
    if not _ACCESSION_RE.match(s):
        raise AccessionError(f"accession fails {_ACCESSION_RE.pattern}: {s!r}")
    return s.split("_", 1)[1].split(".", 1)[0]


def _default_quarantine_path() -> str:
    """Locate qc_contaminated_genomes.csv under the active build's tables dir (outputs/<version>
    for a release snapshot, outputs/<date> for an update), read pandas-free from CURRENT.json."""
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    date = None
    try:
        with open(os.path.join(repo, "data", "inputs", "frozen", "CURRENT.json"),
                  encoding="utf-8") as fh:
            date = json.load(fh).get("snapshot_date")
    except (OSError, ValueError):
        date = None
    return os.path.join(repo, version.output_root(date), "tables", "qc_contaminated_genomes.csv")


DEFAULT_QUARANTINE_PATH = _default_quarantine_path()


def load_quarantine(path: str = DEFAULT_QUARANTINE_PATH) -> set:
    """Return the set of quarantined numeric accession cores.

    Raises FileNotFoundError if the list is absent (the gate has not run -- never treat that as
    an empty quarantine). Each accession is validated; a malformed id is raised, not skipped."""
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"quarantine list not found: {path}\n"
            f"  The genome-coherence gate has not run. Build it first: `python3 src/emit.py` "
            f"(writes qc_contaminated_genomes.csv). A missing list is NOT an empty quarantine."
        )
    cores: set = set()
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or "accession" not in reader.fieldnames:
            raise ValueError(f"{path}: no 'accession' column (found {reader.fieldnames})")
        for row in reader:
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            cores.add(accession_core(acc))  # raises on a malformed id
    return cores


def is_quarantined(accession, cores: set) -> bool:
    """True iff `accession` (any GCA/GCF spelling or version) names a quarantined assembly.
    A non-assembly id (an LPSN 16S accession, a seqid) is not a quarantined assembly -> False."""
    if not is_accession(accession):
        return False
    return accession_core(accession) in cores


def pair_quarantined(a, b, cores: set) -> bool:
    """True iff either member of a genome pair is quarantined (drops the pair from any genome-level measure)."""
    return is_quarantined(a, cores) or is_quarantined(b, cores)


def partition(accessions, cores: set):
    """Split `accessions` into (kept, dropped) by quarantine membership, preserving order."""
    kept, dropped = [], []
    for a in accessions:
        (dropped if is_quarantined(a, cores) else kept).append(a)
    return kept, dropped
