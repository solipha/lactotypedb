#!/usr/bin/env python3
"""Name-resolution guard. Standalone, build-only. **Not imported by the pipeline.**

    python3 validation/guard_rhamnosus.py [path/to/lpsn_raw.json]

The inverted rhamnosus case is the one name in Lactobacillaceae where the correct name and
the modern (2020) combination point opposite ways. LPSN kept *Lactobacillus rhamnosus* as
the correct name (explicitly recommended for medical use) and files *Lacticaseibacillus
rhamnosus*, the combination almost everyone searches, as a suspended synonym pointing back
to it via `lpsn_correct_name_id`. A resolver that keyed on the *form* of the name, or that
dropped the synonym link, would send a search for the modern name to nothing, or to the
wrong code.

This guard asserts the searchable set for the code includes both names (membership, never a
count), and then demonstrates itself going to FAIL on a resolver whose correct-name link has
been cut, so it cannot be a check that only ever passes.
Run it whenever the LPSN snapshot changes.
"""

from __future__ import annotations

import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import snapshot  # noqa: E402
import sources  # noqa: E402

MODERN = "Lacticaseibacillus rhamnosus"   # the 2020 combination, a suspended synonym
RETAINED = "Lactobacillus rhamnosus"      # the correct name LPSN kept


class GuardFailed(Exception):
    """The resolver violated the rhamnosus invariant. This is the guard doing its job."""


def _code_of(idx: "sources.LpsnIndex", name: str):
    _, cid, _ = idx.lookup_name(name)
    return cid


def guard(idx: "sources.LpsnIndex") -> None:
    """Raise GuardFailed unless both names resolve to one code, and that code is the retained name."""
    c_modern = _code_of(idx, MODERN)
    c_retained = _code_of(idx, RETAINED)
    if c_retained is None:
        raise GuardFailed(f"{RETAINED!r} does not resolve to an in-scope code")
    if c_modern is None:
        raise GuardFailed(
            f"the modern combination {MODERN!r} is not searchable: it resolves to nothing. "
            f"A searchable synonym was dropped."
        )
    if c_modern != c_retained:
        raise GuardFailed(
            f"{MODERN!r} -> code {c_modern}, but {RETAINED!r} -> code {c_retained}. "
            f"The two must be one code; the synonym resolves to the wrong object."
        )
    resolved = idx.in_scope[c_modern]["full_name"]
    if resolved != RETAINED:
        raise GuardFailed(
            f"both names resolve to {resolved!r}, expected the retained correct name {RETAINED!r}. "
            f"The resolver followed the form of the name, not lpsn_correct_name_id."
        )


def _cut_synonym_link(lpsn: dict) -> dict:
    """A copy in which the modern combination points at itself: the synonym link is severed."""
    m = copy.deepcopy(lpsn)
    for i, r in m.items():
        if r["full_name"] == MODERN:
            r["lpsn_correct_name_id"] = i
    return m


def main(argv: list[str]) -> int:
    path = argv[0] if argv else snapshot.path("lpsn")
    lpsn = sources.load_lpsn(path)
    print(f"lpsn snapshot: {path}  ({len(lpsn)} records)")

    idx = sources.LpsnIndex(lpsn)
    guard(idx)
    code = _code_of(idx, MODERN)
    print(f"  PASS  {MODERN!r} and {RETAINED!r} both resolve to code {code} = "
          f"{idx.in_scope[code]['full_name']!r}")

    # Non-vacuity: cut the synonym link and prove the guard fires.
    mutated = sources.LpsnIndex(_cut_synonym_link(lpsn))
    try:
        guard(mutated)
    except GuardFailed as e:
        print(f"  FAIL  on the mutated resolver (correct-name link cut):\n         {e}")
    else:
        raise GuardFailed(
            "the guard did NOT fire when the synonym link was cut. It is vacuous: it would "
            "report PASS on the very defect it exists to catch."
        )
    print("guard_rhamnosus: correct on real data, and proven able to go to FAIL.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
