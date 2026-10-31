#!/usr/bin/env python3
"""Name-resolution guard. Standalone, build-only. **Not imported by the pipeline.**

    python3 validation/guard_rhamnosus.py [path/to/lpsn_raw.json]

Lactobacillus rhamnosus and Lacticaseibacillus rhamnosus are two names of one species, and LPSN
has given each of them as the correct name: the 2026-07-11 snapshot keeps Lactobacillus rhamnosus
(recommended for medical use) with Lacticaseibacillus rhamnosus as a suspended synonym pointing to
it, and the 2026-10-29 snapshot gives Lacticaseibacillus rhamnosus. A resolver that keyed on the
form of a name, or that dropped the synonym link, would send a search for one of the two names to
nothing, or to the wrong code.

The guard reads which name is correct from the status field of the snapshot's own records, not
from the resolver it tests. It asserts that both names resolve to one code and that the code is the
correct name (membership, never a count), and then shows itself going to FAIL on a resolver whose
synonym-to-correct-name link has been cut, so it cannot be a check that only ever passes.
Run it whenever the LPSN snapshot changes.
"""

from __future__ import annotations

import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import snapshot  # noqa: E402
import sources  # noqa: E402

NAMES = ("Lacticaseibacillus rhamnosus", "Lactobacillus rhamnosus")


class GuardFailed(Exception):
    """The resolver violated the rhamnosus invariant. This is the guard doing its job."""


def correct_and_synonym(lpsn: dict) -> tuple[str, str]:
    """(the name LPSN records as correct, the other name), read from the records' status fields."""
    correct = sorted(r["full_name"] for r in lpsn.values()
                     if r["full_name"] in NAMES and sources.status_kind(r) == "correct name")
    if len(correct) != 1:
        raise GuardFailed(f"the snapshot records {correct} of {list(NAMES)} as correct names; "
                          f"exactly one is required")
    return correct[0], next(n for n in NAMES if n != correct[0])


def _code_of(idx: "sources.LpsnIndex", name: str):
    _, cid, _ = idx.lookup_name(name)
    return cid


def guard(idx: "sources.LpsnIndex", correct: str, synonym: str) -> None:
    """Raise GuardFailed unless both names resolve to one code, and that code is the correct name."""
    c_synonym = _code_of(idx, synonym)
    c_correct = _code_of(idx, correct)
    if c_correct is None:
        raise GuardFailed(f"{correct!r} does not resolve to an in-scope code")
    if c_synonym is None:
        raise GuardFailed(
            f"the synonym {synonym!r} is not searchable: it resolves to nothing. "
            f"A searchable synonym was dropped."
        )
    if c_synonym != c_correct:
        raise GuardFailed(
            f"{synonym!r} -> code {c_synonym}, but {correct!r} -> code {c_correct}. "
            f"The two must be one code; the synonym resolves to the wrong object."
        )
    resolved = idx.in_scope[c_synonym]["full_name"]
    if resolved != correct:
        raise GuardFailed(
            f"both names resolve to {resolved!r}, expected the correct name {correct!r}. "
            f"The resolver followed the form of the name, not lpsn_correct_name_id."
        )


def _cut_synonym_link(lpsn: dict, synonym: str) -> dict:
    """A copy in which the synonym points at itself: the link to the correct name is severed."""
    m = copy.deepcopy(lpsn)
    for i, r in m.items():
        if r["full_name"] == synonym:
            r["lpsn_correct_name_id"] = i
    return m


def main(argv: list[str]) -> int:
    path = argv[0] if argv else snapshot.path("lpsn")
    lpsn = sources.load_lpsn(path)
    print(f"lpsn snapshot: {path}  ({len(lpsn)} records)")
    correct, synonym = correct_and_synonym(lpsn)
    print(f"  the snapshot records {correct!r} as the correct name and {synonym!r} as its synonym")

    idx = sources.LpsnIndex(lpsn)
    guard(idx, correct, synonym)
    code = _code_of(idx, correct)
    print(f"  PASS  {synonym!r} and {correct!r} both resolve to code {code} = "
          f"{idx.in_scope[code]['full_name']!r}")

    # Non-vacuity: cut the synonym link and prove the guard fires.
    mutated = sources.LpsnIndex(_cut_synonym_link(lpsn, synonym))
    try:
        guard(mutated, correct, synonym)
    except GuardFailed as e:
        print(f"  FAIL  on the mutated resolver (synonym link cut):\n         {e}")
    else:
        raise GuardFailed(
            "the guard did NOT fire when the synonym link was cut. It is vacuous: it would "
            "report PASS on the very defect it exists to catch."
        )
    print("guard_rhamnosus: correct on real data, and proven able to go to FAIL.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
