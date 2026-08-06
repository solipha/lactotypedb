#!/usr/bin/env python3
"""Guard for the tier-4 INSDC type-strain 16S join. Standalone, build-only.

    python3 validation/guard_tier4.py

Tier 4 admits an INSDC 16S only if its /strain, re-verified at consumption, intersects the
code's LPSN type designations. This guard exercises the join's known failure modes: the caller
passes a string cid, strains carry '=' multi-designations and original designations, not just
DSM numbers, and a short/generic strain token (two characters) does not false-match. It shows
the join accepting a verified record and refusing an unverified, too-short, over-IUPAC, or
short-token one.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import emit  # noqa: E402
import sources  # noqa: E402


class _Row:
    def __init__(self, ts: str) -> None:
        self.type_strain_names = ts


def main() -> int:
    CID = "777"  # a STRING, as emit hands it from the codes DataFrame
    row = _Row("DSM 106037;JCM 36039;WCA-sto-4")
    good = {CID: {"accession": "OM658604.1", "strain": "DSM 106037", "seq": "ACGT" * 400}}
    pick = emit._insdc_for_code(CID, row, good)
    if not pick or pick[0] != "OM658604.1":
        raise AssertionError(f"a strain-verified INSDC record was not selected: {pick}")
    print("  PASS  a strain-verified INSDC 16S (DSM 106037) is selected, with a str cid")
    if not emit._insdc_for_code(int(CID), row, good):
        raise AssertionError("an int cid was not handled (str/int robustness)")
    print("  PASS  an int cid is handled too (str/int robustness)")

    # PASS: '=' multi-designation and original designation both match.
    row2 = _Row("DSM 113849;LMG 32671;BIEM52")
    multi = {CID: {"accession": "OM760983.1", "strain": "BIEM52 = DSM 113849", "seq": "ACGT" * 400}}
    if not emit._insdc_for_code(CID, row2, multi):
        raise AssertionError("a '=' multi-designation / original-designation strain did not match")
    print("  PASS  strain 'BIEM52 = DSM 113849' matches on either the original or DSM designation")

    # FAIL: strain not a type designation -> refused.
    if emit._insdc_for_code(CID, row, {CID: {"accession": "X.1", "strain": "XYZ 999", "seq": "ACGT" * 400}}) is not None:
        raise AssertionError("an INSDC record whose strain is not a type designation was accepted")
    print("  FAIL  a record whose /strain is not a type designation is refused")

    # FAIL: too short, and over-IUPAC.
    if emit._insdc_for_code(CID, row, {CID: {"accession": "X.1", "strain": "DSM 106037", "seq": "ACGT" * 250}}) is not None:
        raise AssertionError("a sub-1400 nt INSDC record was accepted")
    over = "N" * 20 + "ACGT" * 395  # 20 / 1600 = 1.25% > 1%
    if emit._insdc_for_code(CID, row, {CID: {"accession": "X.1", "strain": "DSM 106037", "seq": over}}) is not None:
        raise AssertionError("an over-IUPAC INSDC record was accepted")
    print(f"  FAIL  a sub-{emit.MIN_16S_LEN} nt record, and a >1% IUPAC record, are refused")

    # FAIL: a short/generic strain token (< 4 chars) must not false-match.
    row3 = _Row("14;Bb14T")
    if emit._insdc_for_code(CID, row3, {CID: {"accession": "X.1", "strain": "14", "seq": "ACGT" * 400}}) is not None:
        raise AssertionError("a 2-char strain token '14' false-matched; short tokens must be dropped")
    print("  FAIL  a short/generic strain token ('14') cannot false-match (>=4-char rule)")

    print("guard_tier4: verified strain selected (str/int, '=', original designations); "
          "unverified/short/over-IUPAC/short-token refused.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
