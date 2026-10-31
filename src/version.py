#!/usr/bin/env python3
"""The single definition of the database release version, imported everywhere it is used, and of
the other values the database build and the amplicon workflow must share.

This module holds the database release tag and the output paths derived from it, and every call
site imports them from here. A repository release that changes only code and documentation keeps
it, and CITATION.cff names the repository release. Changing the database release is therefore a
one-line edit here, and a hardcoded copy elsewhere in the tree is a divergence `test_lib.py`
reports. This module imports nothing, so even the dependency-light quarantine gate can read the
version without pulling in pandas.

test_lib.py asserts this literal appears in exactly one shipping code file; a second
hardcoded copy makes that check go to FAIL.
"""
from __future__ import annotations

VERSION = "v1.1.0"                    # the current database release tag; the single definition
OUTPUT_ROOT = f"outputs/{VERSION}"    # that release's deposit root (guard_manifest checks it)

# Releases are minted here, infrequently, by the maintainer: each pins a version tag to the
# snapshot date it was built from. An end-user who re-fetches the live sources produces a new
# snapshot, identified by its date rather than by a version. Only a build of a pinned release snapshot writes
# to outputs/<version>; an update writes to outputs/<date>. So a deposited release is never
# overwritten by an update, and every release stays reproducible by its snapshot date after later
# version bumps.
# Release v1.1.0 supersedes v1.0.0, built from the same snapshot, so the snapshot maps to v1.1.0 alone
# and v1.0.0 is rebuilt only from its own tag.
RELEASES = {
    "v1.1.0": "2026-07-11",
}


def build_id(snapshot_date: str | None) -> str:
    """The label for a build of `snapshot_date`: the release version if that snapshot is a pinned
    release, else the snapshot date itself. A None snapshot date falls back to the current release tag."""
    if snapshot_date is None:
        return VERSION
    for ver, snap in RELEASES.items():
        if snap == snapshot_date:
            return ver
    return snapshot_date


def output_root(snapshot_date: str | None) -> str:
    """outputs/<version> for a pinned release snapshot, outputs/<date> for an update snapshot."""
    return f"outputs/{build_id(snapshot_date)}"


def baseline_release(snapshot_date: str) -> tuple[str, str] | None:
    """The changelog baseline, being the latest release strictly before `snapshot_date`, as
    (version, snapshot_date), or None. An update diffs against it; a build of the earliest release
    has no baseline and reports every code as new. ISO dates, so string order is date order."""
    earlier = [(v, s) for v, s in RELEASES.items() if s < snapshot_date]
    return max(earlier, key=lambda vs: vs[1]) if earlier else None


# ---------------------------------------------------------------- the family boundary
#
# 86.5% 16S rRNA gene identity, the family-rank boundary of Yarza et al. 2014, Nat Rev Microbiol
# 12:635-645, Table 1 (doi:10.1038/nrmicro3330). The build quarantines a genome with any copy below
# it (emit.py), qc_16s_coherence.py flags a sequence below it, and step 4 of the amplicon workflow
# excludes an empty compatible set below it (workflow/classify_features_by_rank.py, through
# workflow/paths.py). test_lib.py asserts that this is its one definition.
FAMILY_BOUNDARY = 86.5


# ---------------------------------------------------------------- pinned external tools
#
# Every external tool whose output can reach a deposited artefact is pinned here, once, and
# checked at the point of use by the caller that shells out to it. One definition in code, so a
# change is a one-line edit and a stray literal cannot silently disagree. The conda specs
# (environment.yml, workflow/env/environment.yml) must carry the same values; that copy is
# unavoidable, because conda cannot import this module, so test_lib.py asserts code and specs
# agree and goes to FAIL if either drifts.
#
# Each pin carries the date it was set and its upstream. A version string alone records what is
# pinned, not when it was pinned or where its changelog lives, so it cannot answer whether upstream
# has moved. vsearch 2.30.1 was pinned 2025-10-03, and upstream's changelog for 2.30.5 (2026-03-10)
# reads "fix: out-of-bound look-ups when printing alignment rows ... This is a regression,
# introduced in v2.30.1", naming the pinned version in plain text. A pin reproduces the tool
# exactly, regression included. The date and the upstream are what allow a pin to be checked
# against the changelog.

VSEARCH_VERSION = "2.31.0"
BARRNAP_VERSION = "1.10.5"      # the tool's self-reported version; the conda package is 1.10.6
RIBOTYPER_VERSION = "1.0.5"     # Ribovore; not a conda package (installed per README)
FASTANI_VERSION = "1.34"

# Scope. This records the tools the database build itself shells out to. A tool pinned here but
# never invoked states a dependency the build does not have. The test for inclusion is invocation
# rather than conda-packaging: ribotyper is not a conda package and is pinned here anyway, because
# operons.py runs it and its output reaches a deposited artefact. Tools belonging to the
# classifier (a separate project, excluded from this repository) are recorded in that project's
# own environment record, not here.
TOOL_PINS = {
    "vsearch": {
        "version": VSEARCH_VERSION,
        "pinned_on": "2026-07-17",
        "upstream": "https://github.com/torognes/vsearch",
        "changelog": "https://github.com/torognes/vsearch/blob/master/CHANGELOG.md",
        "conda_spec": True,
        "why": "v2.30.1 (pinned 2025-10-03) introduced upstream regression #618: corrupt qrow/trow "
               "alignment rows. Fixed upstream in v2.30.5 (2026-03-10). v2.31.0 is bioconda's max.",
    },
    "barrnap": {
        "version": BARRNAP_VERSION,
        "pinned_on": "2026-07-13",
        "upstream": "https://github.com/tseemann/barrnap",
        "changelog": "https://github.com/tseemann/barrnap/releases",
        "conda_spec": True,          # spec says barrnap=1.10.6; the tool self-reports 1.10.5
        "why": "0.9 places the ends of the 16S gene differently (~9 nt median shift) and renders a "
               "contaminant 16S a partial, letting a contaminated genome escape the coherence screen.",
    },
    "ribotyper": {
        "version": RIBOTYPER_VERSION,
        "pinned_on": "2026-07-13",
        "upstream": "https://github.com/ncbi/ribovore",
        "changelog": "https://github.com/ncbi/ribovore/releases",
        "conda_spec": False,         # not on conda; installed per README, so no spec to cross-check
        "why": "Ribovore is not a conda package. The pin is checked against the tool's self-report "
               "only, because there is no spec file to compare against.",
    },
    "fastani": {
        "version": FASTANI_VERSION,
        "pinned_on": "2026-07-13",
        "upstream": "https://github.com/ParBLiSS/FastANI",
        "changelog": "https://github.com/ParBLiSS/FastANI/releases",
        "conda_spec": True,
        "why": "ANI decides same-species labelling at the 95% bound. A different version moves the "
               "calibration from which the family-tuned 16S species threshold is derived.",
    },
}
