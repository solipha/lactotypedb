#!/usr/bin/env python3
"""Guard for the live relation_to_type_material -> FromType mapping. Standalone, build-only.

    python3 validation/guard_fromtype.py

The build reads the FTP assembly_summary, not the NCBI Assembly esummary. `acquire._fromtype`
translates its `relation_to_type_material` vocabulary
into the esummary `FromType` vocabulary the build consumes. The load-bearing property is
that this translation never collapses "assembly from heterotypic synonym type material" into
the type class (destroying the four-valued distinction is exactly how a non-type assembly
gets promoted to type), and that an unknown token raises rather than
being silently bucketed. This guard proves both, and shows the unknown-token path going to FAIL.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import acquire  # noqa: E402
import lib  # noqa: E402
import sources  # noqa: E402


def main() -> int:
    # PASS: every relation value seen in the live data maps to its declared class.
    cases = {
        "na": "non_type",
        "assembly from type material": "type",
        "assembly designated as neotype": "type",
        "assembly from heterotypic synonym type material": "heterotypic_synonym_type",
    }
    for rel, want in cases.items():
        got = sources.from_type_class(acquire._fromtype(rel))
        if got != want:
            raise AssertionError(f"{rel!r} -> {got}, expected {want}")
    print("  PASS  every live relation value maps to its declared class")

    # PASS: the load-bearing distinction. Heterotypic does not become 'type'.
    het = sources.from_type_class(acquire._fromtype("assembly from heterotypic synonym type material"))
    if het == "type":
        raise AssertionError("heterotypic synonym type material collapsed into the type class")
    print(f"  PASS  heterotypic synonym type material stays out of the type class ({het})")

    # FAIL: an unknown relation token must raise, never silently pass as non-type.
    try:
        acquire._fromtype("assembly from paratype material")  # in neither vocabulary
    except lib.EnumError as e:
        print(f"  FAIL  an unknown relation token raises rather than silently bucketing:\n         {e}")
    else:
        raise AssertionError(
            "an unknown relation token did NOT raise; it would be silently miscategorised"
        )
    print("guard_fromtype: mapping correct, distinctions preserved, unknown token loud.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
