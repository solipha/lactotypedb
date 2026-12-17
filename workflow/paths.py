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
"""
from __future__ import annotations

import importlib.util as _ilu
import os

# The repository root is the nearest parent folder that holds src/version.py.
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
