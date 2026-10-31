#!/usr/bin/env python
"""Single definition of the on-disk roots the classifier reads and writes.

Every root is derived from this file's own location rather than hardcoded, so the classifier
can move with the repository and a directory rename is a one-line change here instead of a
literal in a dozen scripts. The release version comes from the database's own single
definition, src/version.py, imported by file path, so the classifier cannot silently
disagree with the deposited release it reads.

Roots exposed:
  REPO            .../lactotypedb            (the repository root)
  VERSION         the deposited database release tag  (from src/version.py, its one definition)
  DB_OUTPUT_ROOT  .../lactotypedb/outputs/<VERSION>   (the deposited database outputs)
  CLASSIFIER_OUT  .../lactotypedb/outputs/classifier  (the classifier's own outputs)
  REFSEQ_CACHE    the external RefSeq 16S cache the stackebrandtcurves campaign built
                  (default ~/tools/refseq_cache; override with $REFSEQ_CACHE)
"""
from __future__ import annotations

import importlib.util as _ilu
import os

# The repository root is found by marker rather than by counting parents. This file is read from two
# locations at different depths, the working tree and the deposited copy, so a fixed number of
# parents is right in one and silently wrong in the other. Walking up to the directory that holds
# src/version.py is correct from any depth.
def _find_repo(start):
    d = os.path.dirname(os.path.abspath(start))
    while True:
        if os.path.isfile(os.path.join(d, "src", "version.py")):
            return d
        parent = os.path.dirname(d)
        if parent == d:
            raise RuntimeError(
                "paths.py cannot find the repository root. Expected an ancestor directory "
                "containing src/version.py, walking up from " + os.path.abspath(start))
        d = parent


REPO = _find_repo(__file__)

# The release version has one definition, the database's src/version.py. Load it by path so
# the classifier reads the same tag the database deposits (one definition, no drift).
_vpath = os.path.join(REPO, "src", "version.py")
assert os.path.isfile(_vpath), f"classifier paths.py: repo root looks wrong, no {_vpath}"
_spec = _ilu.spec_from_file_location("_ltdb_version", _vpath)
_ver = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_ver)

VERSION = _ver.VERSION                              # the database release tag
DB_OUTPUT_ROOT = os.path.join(REPO, _ver.OUTPUT_ROOT)   # .../lactotypedb/outputs/<VERSION>
CLASSIFIER_OUT = os.path.join(REPO, "outputs", "classifier")
VSEARCH_VERSION = _ver.VSEARCH_VERSION              # the one vsearch the workflow runs
FAMILY_BOUNDARY = _ver.FAMILY_BOUNDARY              # the 16S family boundary, with its source


def vsearch_problem(binary):
    """(the version line `binary --version` prints, None) where it names exactly the vsearch version
    src/version.py pins, else (that line, what is wrong). vsearch writes its banner to stderr on some
    builds and to stdout on others, so both are read. The shell steps apply the same rule through
    ltdb_check_vsearch in pipeline/repo_root.sh."""
    import re
    import subprocess
    try:
        p = subprocess.run([binary, "--version"], capture_output=True, text=True)
    except FileNotFoundError:
        return "", f"no vsearch at {binary}"
    line = next((ln for ln in (p.stderr + p.stdout).splitlines() if ln.startswith("vsearch v")), "")
    m = re.match(r"vsearch v(\d+\.\d+\.\d+)", line)
    if not m or m.group(1) != VSEARCH_VERSION:
        return line, f"vsearch {VSEARCH_VERSION} is required (src/version.py), found: {line or 'no version line'}"
    return line, None


def check_vsearch(binary):
    """The version line of `binary`, or exit where it is not the pinned vsearch (vsearch_problem)."""
    line, problem = vsearch_problem(binary)
    if problem:
        raise SystemExit(f"FATAL: {problem}")
    return line

# The companion study's code. The two case studies import its figure style rather than
# re-implementing it. It is a separate project outside this repository, and the case studies are the
# only thing here that reads it. Point LTDB_COMPANION_ROOT at its checkout to run them.
COMPANION_ROOT = os.environ.get("LTDB_COMPANION_ROOT", "")


def require_companion(what):
    """Return the companion checkout, or fail with the one instruction that fixes it."""
    if not COMPANION_ROOT or not os.path.isdir(COMPANION_ROOT):
        raise SystemExit(
            f"{what} needs the companion study's code, a separate project outside this repository. "
            f"Set LTDB_COMPANION_ROOT to its checkout and re-run. "
            f"LTDB_COMPANION_ROOT is currently {COMPANION_ROOT or 'unset'}.")
    return COMPANION_ROOT


# The Living Tree Project tables the reference comparison reads. Held outside this repository
# because they are a third-party release rather than a product of this build. Set $LTDB_LTP_DATA to
# where they are unpacked.
LTP_DATA = os.environ.get("LTDB_LTP_DATA", "")


def require_inputs(required):
    """Exit, naming every absent input of `required`, before the caller reads any of them. Each entry
    is (path, the environment variable that relocates it or None, what it is)."""
    missing = [(p, v, w) for p, v, w in required if not os.path.exists(p)]
    if missing:
        raise SystemExit("FATAL: inputs this script reads are absent:\n" + "\n".join(
            f"  {w}: {p}" + (f" (set {v} to its location)" if v else "") for p, v, w in missing))


def require_ltp(what):
    """Return the LTP data directory, or fail with the one instruction that fixes it.

    Called before any path is joined onto it. An unset value joins to a bare relative or root path,
    so the failure would name a file the caller never meant rather than the missing setting.
    """
    if not LTP_DATA or not os.path.isdir(LTP_DATA):
        raise SystemExit(
            f"{what} needs the Living Tree Project tables, a third-party release this repository "
            f"does not redistribute. Set LTDB_LTP_DATA to where they are unpacked and re-run. "
            f"LTDB_LTP_DATA is currently {LTP_DATA or 'unset'}.")
    return LTP_DATA

# The method-comparison campaign's output roots. Each run writes tens of gigabytes, so they sit
# outside the repository and are named by environment variable. The defaults are the layout the
# published campaign used, so an existing tree keeps working without being set.
MATRIX_OUT = os.environ.get("LTDB_MATRIX_OUT", os.path.join(os.path.expanduser("~"), "b2_out_local"))
MATRIX_GG_OUT = os.environ.get("LTDB_MATRIX_GG_OUT", os.path.join(os.path.expanduser("~"), "b2_out_gg"))
LTP_RAW = os.environ.get("LTDB_LTP_RAW", os.path.join(os.path.expanduser("~"), "unassigner_ltp_raw"))
GG_TRAINING = os.environ.get("LTDB_GG_TRAINING", "")

# The RefSeq 16S cache the stackebrandtcurves campaign builds. Held outside the repository for its
# size, and rebuilt rather than shipped.
REFSEQ_CACHE = os.environ.get(
    "REFSEQ_CACHE", os.path.join(os.path.expanduser("~"), "tools", "refseq_cache")
)
