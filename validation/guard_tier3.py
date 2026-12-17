#!/usr/bin/env python3
"""Guard for the tier-3 RefSeq NR_ join. Standalone, build-only.

    python3 validation/guard_tier3.py

Tier 3 holds type-strain records only: a RefSeq NR_ 16S record may represent a code only if the
name it is filed under resolves to that code and the strain it names is one of the code's LPSN
type-strain designations. The failure mode this guards against is accepting an NR_ record on
the strength of the name alone, when the strain is not the type strain (an unverified,
non-type sequence entering a type-strain database). The guard shows the join accepting a
verified record and refusing an unverified or too-short one.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import emit  # noqa: E402


class _StubIdx:
    """Just enough LpsnIndex for the join: name -> code, and in_scope[code]['full_name']."""

    def __init__(self, name_to_code: dict, in_scope: dict) -> None:
        self._m = name_to_code
        self.in_scope = in_scope

    def lookup_name(self, name: str):
        return frozenset(), self._m.get(name), "exact"


class _Row:
    def __init__(self, ts: str) -> None:
        self.type_strain_names = ts


def main() -> int:
    CID = 999
    idx = _StubIdx({"Lactobacillus exemplaris": CID}, {CID: {"full_name": "Lactobacillus exemplaris"}})
    code = _Row("ATCC 12345;DSM 999")  # the code's LPSN type strains

    # PASS: NR_ record filed under the name, strain == a type strain, long enough.
    nr_ok = {"Lactobacillus exemplaris": [
        {"acc": "NR_000001.1", "seq": "ACGT" * 400, "strain": "ATCC12345", "complete": True, "len": 1600},
    ]}
    pick = emit._nr_for_code(str(CID), code, nr_ok, idx)
    if not pick or pick[0] != "NR_000001.1":
        raise AssertionError(f"a verified NR_ record was not selected: {pick}")
    print(f"  PASS  a verified type-strain NR_ record is selected ({pick[0]})")

    # FAIL: same name, and the strain is not a type strain -> abstains rather than accepting.
    nr_wrong_strain = {"Lactobacillus exemplaris": [
        {"acc": "NR_000002.1", "seq": "ACGT" * 400, "strain": "XYZ 000", "complete": True, "len": 1600},
    ]}
    if emit._nr_for_code(str(CID), code, nr_wrong_strain, idx) is None:
        print("  FAIL  an NR_ record whose strain is not the type strain is refused (code abstains)")
    else:
        raise AssertionError("an unverified (non-type strain) NR_ record was accepted into a type database")

    # FAIL: verified strain but below the length threshold -> refused.
    nr_short = {"Lactobacillus exemplaris": [
        {"acc": "NR_000003.1", "seq": "ACGT" * 250, "strain": "ATCC12345", "complete": True, "len": 1000},
    ]}
    if emit._nr_for_code(str(CID), code, nr_short, idx) is None:
        print(f"  FAIL  a verified NR_ record below the {emit.MIN_16S_LEN} nt length threshold is refused")
    else:
        raise AssertionError("a too-short NR_ record was accepted")

    # FAIL: verified strain, long enough, but > 1% IUPAC ambiguity -> refused (deposited-record cap).
    import sources
    good_seq = "ACGT" * 400            # 1600 nt
    n_over = int(sources.MAX_DEPOSITED_IUPAC_FRACTION * 1600) + 5
    ambiguous = ("N" * n_over) + good_seq[n_over:]
    nr_iupac = {"Lactobacillus exemplaris": [
        {"acc": "NR_000004.1", "seq": ambiguous, "strain": "ATCC12345", "complete": True, "len": 1600},
    ]}
    if emit._nr_for_code(str(CID), code, nr_iupac, idx) is None:
        print(f"  FAIL  a verified NR_ record above the {sources.MAX_DEPOSITED_IUPAC_FRACTION:.0%} "
              f"IUPAC tolerance ({n_over} ambiguous) is refused")
    else:
        raise AssertionError("an over-IUPAC NR_ record was accepted")

    # NR_ headers that omit the word 'strain', and strains joined by '=', must parse and
    # match. Real records look like 'Levilactobacillus brevis ATCC 14869 = DSM 20054 16S rRNA ...';
    # requiring 'strain' would silently drop the type strains of records shaped this way.
    h = "NR_116238.1 Levilactobacillus brevis ATCC 14869 = DSM 20054 16S ribosomal RNA, partial sequence"
    m = emit._NR_HEADER.match(h)
    if not m or m.group(2) != "Levilactobacillus brevis" or "DSM 20054" not in m.group(3):
        raise AssertionError(f"an NR_ header without the 'strain' keyword did not parse: {m and m.groups()}")
    print("  PASS  an NR_ header without 'strain' parses (organism + multi-designation strain)")

    idx2 = _StubIdx({"Levilactobacillus brevis": CID}, {CID: {"full_name": "Levilactobacillus brevis"}})
    code2 = _Row("DSM 20054;JCM 1059")  # LPSN lists DSM 20054, but NOT the record's ATCC 14869
    nr_multi = {"Levilactobacillus brevis": [
        {"acc": "NR_116238.1", "seq": "ACGT" * 400, "strain": "ATCC 14869 = DSM 20054", "complete": False, "len": 1600},
    ]}
    if not (emit._nr_for_code(str(CID), code2, nr_multi, idx2) or [None])[0] == "NR_116238.1":
        raise AssertionError("a '=' multi-designation strain did not match on the LPSN-listed DSM 20054")
    print("  PASS  strain 'ATCC 14869 = DSM 20054' matches via the LPSN-listed DSM 20054 ('=' split)")

    # Headers of NCBI that name the type strain beside another number, without '=' between them.
    for field, number in (("DSM 11664 strain LA 5", "DSM 11664"), ("KCTC 3537 strain DSM 20189", "DSM 20189"),
                          ("type strain: TMW 1.1236", "TMW 1.1236"), ("DSM 20054T", "DSM 20054")):
        rec = {"Lactobacillus exemplaris": [{"acc": "NR_000005.1", "seq": "ACGT" * 400, "strain": field, "complete": True, "len": 1600}]}
        if not emit._nr_for_code(str(CID), _Row(f"XX 1;{number}"), rec, idx):
            raise AssertionError(f"strain field {field!r} did not match the type strain {number}")
        if emit._nr_for_code(str(CID), _Row(f"XX 1;{number}1"), rec, idx):
            raise AssertionError(f"strain field {field!r} matched {number}1, a longer number")
    print("  PASS  'DSM 11664 strain LA 5' and 'type strain: TMW 1.1236' match their type strain, and no longer number")

    print("guard_tier3: verified strain selected; unverified/too-short/over-IUPAC refused; "
          "the shapes of NCBI's strain fields parse.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
