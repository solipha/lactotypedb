#!/usr/bin/env python3
"""The single definition of the database release version, imported everywhere it is used, and of
the other values the database build and the amplicon workflow must share.

This module holds the database release tag and the output paths derived from it, and every call
site imports them from here. A repository release that changes only code and documentation keeps
it, and CITATION.cff names the repository release. Changing the database release is therefore a
one-line edit here, and a hardcoded copy elsewhere in the tree is a divergence `test_lib.py`
reports. This module imports nothing, so the workflow's scripts can read it in an environment without pandas.

test_lib.py asserts this literal appears in exactly one shipping code file; a second
hardcoded copy makes that check go to FAIL.
"""
from __future__ import annotations

VERSION = "v1.2.0"                    # the current database release tag; the single definition
OUTPUT_ROOT = f"outputs/{VERSION}"    # that release's deposit root (guard_manifest checks it)

# Releases are minted here, infrequently, by the maintainer: each pins a version tag to the
# snapshot date it was built from. An end-user who re-fetches the live sources produces a new
# snapshot, identified by its date rather than by a version. Only a build of a pinned release snapshot writes
# to outputs/<version>; an update writes to outputs/<date>. So a deposited release is never
# overwritten by an update.
#
# The entries stand in the order of release, and the last one is the current release. The current code
# builds that one alone under its version. Any other snapshot builds into outputs/<date>, also the
# snapshot of an earlier release, because only that release's own tag rebuilds it. v1.0.0 is left out,
# because v1.1.0 carries its 460 sequences unchanged.
RELEASES = {
    "v1.1.0": "2026-07-11",
    "v1.2.0": "2026-12-16",
}

# Where an earlier release that this repository holds is kept. v1.1.0 is the release of the published
# article and stands apart from the current one, in article_v1.1.0/.
EARLIER_RELEASE_ROOT = {"v1.1.0": "article_v1.1.0/database"}


def build_id(snapshot_date: str | None) -> str:
    """The label for a build of `snapshot_date`: the current release where it is pinned to that
    snapshot, else the snapshot date itself. A None snapshot date falls back to the release tag."""
    if snapshot_date is None or snapshot_date == RELEASES[list(RELEASES)[-1]]:
        return list(RELEASES)[-1]
    return snapshot_date


def output_root(snapshot_date: str | None) -> str:
    """outputs/<version> for a pinned release snapshot, outputs/<date> for an update snapshot."""
    return f"outputs/{build_id(snapshot_date)}"


def baseline_release(snapshot_date: str) -> tuple[str, str] | None:
    """The changelog baseline as (version, snapshot_date), or None. A release diffs against the
    release before it in RELEASES, whichever snapshots the two were built from. An update diffs
    against the last release of an earlier snapshot. The first release has no baseline and reports
    every code as new. ISO dates, so string order is date order."""
    order = list(RELEASES.items())
    label = build_id(snapshot_date)
    if label in RELEASES:
        i = [v for v, _s in order].index(label)
        return order[i - 1] if i else None
    earlier = [(v, s) for v, s in order if s < snapshot_date]
    return earlier[-1] if earlier else None


# ---------------------------------------------------------------- the family boundary
#
# 86.5% 16S rRNA gene identity, the family-rank boundary of Yarza et al. 2014, Nat Rev Microbiol
# 12:635-645, Table 1 (doi:10.1038/nrmicro3330). The build quarantines a genome with any copy below
# it (emit.py), and step 4 of the amplicon workflow
# excludes an empty compatible set below it (workflow/classify_features_by_rank.py, through
# workflow/paths.py). test_lib.py asserts that this is its one definition.
FAMILY_BOUNDARY = 86.5

# The 16S copy policy of operons.py, which emit.py applies and checks.py tests. A copy reaches
# MIN_16S_LEN nt and LONGEST_COPY_FRACTION of the longest complete copy of its genome.
MIN_16S_LEN = 1400
LONGEST_COPY_FRACTION = 0.99
# A genome copy that lacks this many consecutive nt of the type strain's LPSN 16S record does not represent
# the type strain. On the snapshots of 2026-07-11 and 2026-12-16 the copy chosen for Weissella bombi lacks 74 nt
# and every other one at most 3 nt, so any value from 4 to 74 gives the same records.
LOST_STRETCH = 20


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
RIBOTYPER_VERSION = "1.0.5"     # Ribovore; not a conda package (installed per BUILDING.md)
# The install.sh of that Ribovore tag, which setup_external_tools.sh runs only where it has this sha256.
RIBOVORE_INSTALLER_SHA256 = "a23e58b4a30306dbc4d5e8bba0127c20b016fb1bd0d7921221ffbb25feb97bde"
FASTANI_VERSION = "1.34"

# Scope. This records the tools the database build itself shells out to. A tool pinned here but
# never invoked states a dependency the build does not have. The test for inclusion is invocation
# rather than conda-packaging: ribotyper is not a conda package and is pinned here anyway, because
# operons.py runs it and its output reaches a deposited artefact. Tools of the amplicon workflow
# are recorded in workflow/env/.
TOOL_PINS = {
    "vsearch": {
        "version": VSEARCH_VERSION,
        "pinned_on": "2026-07-17",
        "upstream": "https://github.com/torognes/vsearch",
        "changelog": "https://github.com/torognes/vsearch/releases",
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
        "conda_spec": False,         # not on conda; installed per BUILDING.md, so no spec to cross-check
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
