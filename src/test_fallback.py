#!/usr/bin/env python3
"""The fallback's primitives, each shown going to FAIL, plus the parity test that licenses the
extractor.

    python3 src/test_fallback.py

Why a parity test rather than a unit test alone. fallback.py locates a primer site by a rule whose
semantics are matched to unassigner 1.1.1's `trimragged` CompleteMatcher, because that tool cut
the region references this project's classifier already uses. The match is a statement about how a
third-party tool behaves, so it is tested against that tool's own output. Where real trimragged
output is on disk, this compares insert against insert and FAILs on any difference. Where it is
not, it prints that and returns a non-zero count of skipped comparisons, so the skipped count
appears in the result alongside the comparisons that ran.

The tool's own quirks are pinned here as tests, because each one is a place an apparently
equivalent" reimplementation diverges:
  - a literal N in the query matches a literal N in the sequence; it is a substring search, not
    a wildcard match, and that is how an IUPAC base in a deposited 16S is matched at all;
  - every 0-mismatch expansion is tried before any 1-mismatch expansion, so an exact site wins
    over a nearer-but-earlier-enumerated inexact one;
  - the reverse primer is reverse-complemented per expansion before the mismatch tiers are
    built, not after.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import fallback  # noqa: E402
import lib  # noqa: E402

# The classifier is a separate project, excluded from this repository (.gitignore). Where it is
# present on disk its trimragged output is the parity target; where it is absent the parity test
# reports that it could not run.
CLASSIFIER_REGIONS = "outputs/classifier/regions"
CLASSIFIER_REF = "outputs/classifier/db/unassigner_species.fasta"

_fails = 0


def ok(name: str, cond: bool, detail: str = "") -> None:
    global _fails
    if cond:
        print(f"  PASS  {name}")
    else:
        _fails += 1
        print(f"  FAIL  {name}  {detail}")


def show_fail(name: str, cond: bool, detail: str) -> None:
    """A primitive shown going to FAIL: the negative control for the test above it."""
    ok(f"{name} (known-FAIL fires)", cond, detail)


def test_deambiguate() -> None:
    print("\ndeambiguate: a degenerate primer expands to every literal it stands for")
    ok("N expands to four", fallback.deambiguate("N") == ["T", "C", "A", "G"],
       str(fallback.deambiguate("N")))
    ok("W expands to two, in table order", fallback.deambiguate("W") == ["T", "A"],
       str(fallback.deambiguate("W")))
    ok("two degenerate positions give the product",
       len(fallback.deambiguate("CCTACGGGNGGCWGCAG")) == 8)
    ok("a literal primer expands to itself",
       fallback.deambiguate("GTGCCAGC") == ["GTGCCAGC"])
    show_fail("expansion order is not alphabetical",
              fallback.deambiguate("N") != sorted(fallback.deambiguate("N")),
              "if this ever passes, the enumeration order changed and site choice moved with it")


def test_revcomp() -> None:
    print("\nreverse complement of the reverse primer site")
    ok("revcomp is an involution",
       fallback.revcomp_primer(fallback.revcomp_primer("GGACTACAGGGTATCTAAT")) ==
       "GGACTACAGGGTATCTAAT")
    ok("revcomp is computed per expansion, before the mismatch tiers",
       fallback.query_tiers([fallback.revcomp_primer(q)
                             for q in fallback.deambiguate("GGWC")], 0)[0][0] == "GACC")


def test_exact_and_mismatch_tiers() -> None:
    print("\nsite location: exact first, then one mismatch, then nothing")
    fwd = fallback.query_tiers(fallback.deambiguate("ACGTACGT"), 1)
    seq = "TTTT" + "ACGTACGT" + "GGGG"
    ok("exact site found at its leftmost position",
       fallback.find_site(seq, fwd) == (4, 12, "Exact"))
    seq1 = "TTTT" + "ACGTACGA" + "GGGG"          # one substitution in the last base
    got = fallback.find_site(seq1, fwd)
    ok("one-mismatch site found and labelled",
       got is not None and got[:2] == (4, 12) and got[2] == "Complete, 1 mismatch", str(got))
    seq2 = "TTTT" + "ACGTACAA" + "GGGG"          # two substitutions
    ok("two mismatches are not located at MAX_MISMATCH=1",
       fallback.find_site(seq2, fwd) is None, str(fallback.find_site(seq2, fwd)))
    show_fail("a sequence with no site returns None, not a zero offset",
              fallback.find_site("TTTTTTTTTTTT", fwd) is None, "")
    both = "ACGTACGA" + "TTTT" + "ACGTACGT"      # inexact site first, exact site second
    got = fallback.find_site(both, fwd)
    ok("an exact site later in the sequence beats an inexact site earlier",
       got == (12, 20, "Exact"), str(got))


def test_n_matches_iupac() -> None:
    print("\na literal N in the query matches an IUPAC N in the sequence (substring, not wildcard)")
    exact_only = fallback.query_tiers(fallback.deambiguate("ACGTACGT"), 0)
    fwd = fallback.query_tiers(fallback.deambiguate("ACGTACGT"), 1)
    ok("N in the reference is matched by the mismatch expansion",
       fallback.find_site("TTTT" + "ACGTACGN" + "GG", fwd) == (4, 12, "Complete, 1 mismatch"))
    ok("two Ns in the reference are not matched at MAX_MISMATCH=1",
       fallback.find_site("TTTT" + "ACGTACNN" + "GG", fwd) is None)
    # The negative control for the test above. The mismatch tier is what reaches an N in the
    # reference, not any wildcard behaviour. At tier 0 the same sequence must not match, because
    # the search is a substring search and no expansion of the primer contains an N.
    show_fail("an N in the reference is not matched by the exact tier",
              fallback.find_site("TTTT" + "ACGTACGN" + "GG", exact_only) is None,
              "if this matches, N is behaving as a wildcard and every near-primer site in every "
              "N-bearing sequence would be located")


def test_cut_region() -> None:
    print("\ncut_region: primers removed, insert returned, both sites required")
    fwd_p, rev_p = "ACGTACGT", "TTGGTTGG"
    f = fallback.query_tiers(fallback.deambiguate(fwd_p), 1)
    r = fallback.query_tiers([fallback.revcomp_primer(q) for q in fallback.deambiguate(rev_p)], 1)
    insert = "A" * 60
    seq = "GGGG" + fwd_p + insert + fallback.revcomp_primer(rev_p) + "CCCC"
    got, fh, rh = fallback.cut_region(seq, f, r)
    ok("insert is what lies between the two sites, primers removed",
       got == insert and fh == "Exact" and rh == "Exact", f"{got!r} {fh} {rh}")
    got, fh, rh = fallback.cut_region("GGGG" + fwd_p + insert, f, r)
    ok("no reverse site means no region", got is None and rh == "unmatched", f"{got!r} {rh}")
    got, fh, rh = fallback.cut_region(insert + fallback.revcomp_primer(rev_p), f, r)
    ok("no forward site means no region, and the reverse stage is not run",
       got is None and fh == "unmatched" and rh == "not_run", f"{got!r} {fh} {rh}")
    short = "GGGG" + fwd_p + "A" * (fallback.MIN_INSERT_LEN - 1) + \
        fallback.revcomp_primer(rev_p)
    got, _, rh = fallback.cut_region(short, f, r)
    ok(f"an insert below MIN_INSERT_LEN={fallback.MIN_INSERT_LEN} is not returned",
       got is None and rh == "below_min_insert_len", f"{got!r} {rh}")


def test_primers_tsv_is_the_one_definition() -> None:
    print("\nprimers.tsv: one definition, and no silent copy disagreeing with it")
    prim = fallback.load_primers()
    ok("every region carries both primers and a source citation",
       all(p["fwd_primer"] and p["rev_primer"] and p["source"] for p in prim))
    ok("region names are unique", len({p["region"] for p in prim}) == len(prim))
    ok("regions are in a stable order",
       [p["region"] for p in prim] == sorted(p["region"] for p in prim))
    # Where a copy is unavoidable, assert it equals the canonical definition. The amplicon workflow
    # ships its own copy so it can run from a deposit without reaching into src/, and that copy is
    # what can drift.
    copy = "workflow/primers.tsv"
    if os.path.exists(copy):
        same = lib.sha256_file(copy) == lib.sha256_file(fallback.PRIMERS_TSV)
        ok("the workflow's copy of primers.tsv is byte-identical to the tracked one", same,
           f"{copy} has drifted from {fallback.PRIMERS_TSV}; the two artefacts would then name "
           f"different regions by the same label")
    else:
        print(f"  n/a   {copy} is not on disk (it is untracked); no copy to cross-check")


def test_parity_with_trimragged() -> int:
    """Insert-by-insert against real trimragged output. Returns the number of comparisons made."""
    print("\nparity with unassigner 1.1.1 trimragged, on the 460-sequence reference")
    if not (os.path.isdir(CLASSIFIER_REGIONS) and os.path.exists(CLASSIFIER_REF)):
        print(f"  n/a   {CLASSIFIER_REGIONS} or {CLASSIFIER_REF} absent (the classifier is a "
              f"separate project, excluded from this repository).")
        print("        NO PARITY COMPARISON WAS MADE. The extractor is unlicensed on this "
              "machine until it is run where that output exists.")
        return 0
    ref = dict(lib.read_fasta(CLASSIFIER_REF))
    n_cmp = 0
    for p in fallback.load_primers():
        reg = p["region"]
        tool_fp = f"{CLASSIFIER_REGIONS}/{reg}.fasta"
        # Every file the loop below opens, not just the first. The guard checked `_fwd_stats.tsv`
        # only, while the stage loop reads `_rev_stats.tsv` too, so a fixture carrying one and not
        # the other raised FileNotFoundError instead of reporting the region as absent: a guard
        # narrower than the code it guards.
        stats_fps = [f"{CLASSIFIER_REGIONS}/{reg}_{stage}_stats.tsv" for stage in ("fwd", "rev")]
        missing = [p for p in [tool_fp, *stats_fps] if not os.path.exists(p)]
        if missing:
            print(f"  n/a   {reg}: no trimragged output on disk "
                  f"({len(missing)} of {len(stats_fps) + 1} files absent)")
            continue
        tool = dict(lib.read_fasta(tool_fp))
        # Compare only where trimragged located both sites without its partial or alignment
        # stages: those two stages are deliberately absent here, so an insert they produced is
        # a different quantity and comparing against it would be comparing two rules.
        how = {}
        for stage in ("fwd", "rev"):
            for line in lib.read_text_lf(f"{CLASSIFIER_REGIONS}/{reg}_{stage}_stats.tsv").split("\n"):
                if not line:
                    continue
                f = line.split("\t")
                how.setdefault(f[0], []).append(f[1])
        fwd_t, rev_t = fallback.region_tiers(p)
        agree = disagree = 0
        examples = []
        for sid, tool_ins in sorted(tool.items()):
            # trimragged keys its stats by the header's first whitespace token and its FASTA by
            # the whole header. Looking the one up with the other returns nothing for every row,
            # and zero comparisons then reads as agreement.
            tiers = how.get(sid.split()[0], [])
            if len(tiers) != 2 or any(t not in ("Exact", "Complete, 1 mismatch") for t in tiers):
                continue
            ours, _f, _r = fallback.cut_region(ref[sid].upper(), fwd_t, rev_t)
            n_cmp += 1
            if ours == tool_ins:
                agree += 1
            else:
                disagree += 1
                if len(examples) < 3:
                    examples.append(f"{sid.split()[0]}: ours {len(ours or '')} nt, "
                                    f"tool {len(tool_ins)} nt")
        ok(f"{reg}: {agree} inserts byte-identical to trimragged",
           disagree == 0 and agree > 0,
           f"{disagree} differ of {agree + disagree} compared, e.g. {examples}"
           if disagree else "zero comparisons made: the parity test is vacuous for this region")
    print(f"  {n_cmp} inserts compared against real trimragged output")
    return n_cmp


def main() -> int:
    lib.provenance(fallback)
    test_deambiguate()
    test_revcomp()
    test_exact_and_mismatch_tiers()
    test_n_matches_iupac()
    test_cut_region()
    test_primers_tsv_is_the_one_definition()
    n_cmp = test_parity_with_trimragged()
    print(f"\n{_fails} failure(s); {n_cmp} trimragged parity comparisons")
    if n_cmp == 0:
        print("NOTE: the parity comparison did not run. That is a missing licence for the "
              "extractor, not a pass.")
    return 1 if _fails else 0


if __name__ == "__main__":
    sys.exit(main())
