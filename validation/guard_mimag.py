#!/usr/bin/env python3
"""Guard for the CheckM MIMAG genome admission gate. Standalone, build-only.

    python3 validation/guard_mimag.py

A type genome may contribute a 16S copy only if it passes
CheckM MIMAG (>= 90 % complete and <= 5 % contamination), two independent gates, on NCBI v1
values. The missing-value policy: a genome CheckM confirms below standard is
rejected, and the selection code falls back; a genome with no CheckM value is not condemned on absent
evidence, but is assumed worst in the rank, so a confirmed-good genome replaces it.

This guard shows a passing genome admitted, and a genome failing either gate rejected (the check
going to FAIL, driving fallback); and a confirmed-good genome outranking a better-assembled but
CheckM-missing one, so "the genome with better values replaces the missing one."
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import sources  # noqa: E402


def main() -> int:
    # PASS: both gates pass -> admitted.
    if sources.passes_mimag("95.0", "2.0") != "true" or not sources.genome_admitted("true"):
        raise AssertionError("a genome >=90% complete and <=5% contam was not admitted")
    print(f"  PASS  95% complete / 2% contam -> admitted "
          f"(gate: >= {sources.MIMAG_MIN_COMPLETENESS} / <= {sources.MIMAG_MAX_CONTAMINATION})")

    # FAIL: each gate independently rejects, and a rejected genome is not admitted (falls back).
    if sources.passes_mimag("85.0", "2.0") != "false":
        raise AssertionError("a genome below the completeness gate was NOT rejected")
    if sources.passes_mimag("95.0", "8.0") != "false":
        raise AssertionError("a genome above the contamination gate was NOT rejected")
    if sources.genome_admitted("false"):
        raise AssertionError("a CheckM-confirmed-failing genome was admitted")
    print("  FAIL  85% complete, and 8% contam, each rejected -> code falls back down the ladder")

    # FAIL: a present value that confirms failure rejects even when the other value is absent.
    # (Real data: assemblies carry completeness 80.6% with contamination missing.)
    if sources.passes_mimag("80.64", "") != "false":
        raise AssertionError("80.6% complete with contamination absent was not rejected; a "
                             "missing value must not rescue a confirmed-failing gate")
    if sources.passes_mimag("", "9.0") != "false":
        raise AssertionError("9% contamination with completeness absent was not rejected")
    print("  FAIL  80.6% complete (contam absent) rejected; a missing value cannot rescue a failing gate")

    # PASS: a passing value with the other absent stays 'unknown' (cannot be confirmed).
    if sources.passes_mimag("95.0", "") != "unknown" or sources.passes_mimag("", "1.0") != "unknown":
        raise AssertionError("a single passing value was wrongly treated as a full pass/fail")
    print("  PASS  a single passing value with the other absent is 'unknown', not a silent pass")

    # Missing value: unknown, admitted but assumed worst in the rank.
    if sources.passes_mimag("", "") != "unknown" or not sources.genome_admitted("unknown"):
        raise AssertionError("a missing CheckM value was not handled as admitted/unknown")
    confirmed_good = {"AssemblyAccession": "GCA_000000002.1", "AssemblyStatus": "Contig",
                      "ContigN50": "1000", "CheckmCompleteness": "99", "CheckmContamination": "0.5"}
    checkm_missing = {"AssemblyAccession": "GCF_000000001.1", "AssemblyStatus": "Complete Genome",
                      "ContigN50": "9999999", "CheckmCompleteness": "", "CheckmContamination": ""}
    winner = min([confirmed_good, checkm_missing], key=sources.rank_type_genome)["AssemblyAccession"]
    if winner != "GCA_000000002.1":
        raise AssertionError(
            "a better-assembled but CheckM-missing genome was preferred over a confirmed-good one; "
            "missing was not assumed worst in the rank"
        )
    print("  PASS  a confirmed-good genome outranks a better-assembled but CheckM-missing one "
          "(missing = worst)")
    print("guard_mimag: gate rejects confirmed-fail, admits-but-deprioritises missing, prefers confirmed-good.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
