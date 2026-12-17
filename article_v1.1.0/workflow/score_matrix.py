#!/usr/bin/env python3
"""Score the overnight matrix into one table. Every number a figure carries comes from this table.

The axis is resolution. Each query is an in-silico region extracted from one of the 460 type
strains. The question is whether Unassigner leaves exactly that species compatible and nothing else.

Compatibility rule: probability_incompatible < 0.5. Tanes 2024 p.5 states it. "An ASV was marked as
compatible with a named species if the rule-out probability was less than 0.5. This threshold was
picked due to the bimodal distribution of the probabilities with peaks around 0 and 1 (Fig. S4)."
The value is cited, not derived here and not tuned.

The four outcomes are exhaustive and are asserted to sum to n. A scorer whose categories do not
cover every query drops the uncovered ones from the denominator, which removes an error rate from
the report.
    correct1  |set| == 1 and the expected species is in it
    wrong1    |set| == 1 and it holds another species          <- the misassignment rate
    ambiguous |set| >= 2
    none      |set| == 0                                        <- reported novel

Name reconciliation, and what it changes
----------------------------------------
The reference carries LPSN-current names, and LTP 08_2023 carries LTP's names, which are three years
old and predate several Lactobacillaceae transfers. Scoring "Lactobacillus rhamnosus" (LTP) against
the expected "Lacticaseibacillus rhamnosus" as a wrong call would derive a misassignment rate from
nomenclature. Tanes reached the same wall and reconciled through NCBI Taxonomy (M&M p.10).

Reconciliation here is on the epithet plus the type strain accession, and the size of the
reconciliation is reported:
  - same_binomial     : names agree exactly after subspecies collapse
  - same_epithet_only : genus differs, epithet agrees  -> a transfer (e.g. the LoRN cases)
  - different         : a different organism
Only "different" counts as wrong. The other two are one species under two nomenclatures. The count
of same_epithet_only is printed, so the size of the reconciliation is visible. A homonym
guard fires where an epithet maps to more than one genus in the roster, because the epithet alone
cannot decide there (19 epithets are shared across genera in the 434).
"""

import argparse
import collections
import csv
import glob
import os
import sys

import paths

from species_rank import species_rank as collapse, epithet

CUTOFF = 0.5              # Tanes 2024 p.5. Cited, not derived. Do not tune.

# The roots come from paths.py, which is their one definition. Counting parents from this file
# instead would count one level too far from workflow/, resolving every root to the directory above
# the repository.
_CLS = paths.CLASSIFIER_OUT
CANONICAL = os.path.join(_CLS, "canonical_species.tsv")
LABEL_MAP = os.path.join(_CLS, "canonical_label_map.tsv")


# collapse (species-rank fold) and epithet: imported from species_rank, one shared definition with
# classify.py and unified_score.py so the species-rank fold cannot diverge.


def load_expected():
    """query_id (accession) -> canonical binomial, from the single species ground truth."""
    exp = {}
    with open(CANONICAL) as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r)
        for row in r:
            if len(row) >= 2:
                exp[row[0]] = row[1]
    if not exp:
        sys.exit(f"FAIL: {CANONICAL} yielded no rows")
    return exp


def load_label_map():
    m = {}
    if os.path.exists(LABEL_MAP):
        with open(LABEL_MAP) as f:
            r = csv.reader(f, delimiter="\t")
            next(r, None)
            for row in r:
                if len(row) >= 2:
                    m[row[0]] = row[1]
    return m


def relation(called, expected, homonyms):
    """How does a called name relate to the expected one? Never silently 'close enough'."""
    c, e = collapse(called), collapse(expected)
    if c == e:
        return "same_binomial"
    ce, ee = epithet(called), epithet(expected)
    if ce and ce == ee:
        # An epithet shared across genera cannot decide on its own.
        if ee in homonyms:
            return "different"
        return "same_epithet_only"
    return "different"


def read_cell(path):
    """query_id -> {species: probability_incompatible}, plus the count of no-candidate queries.

    Unassigner emits a row with every field = "NA" when a query has no candidate species at all,
    i.e. nothing cleared its >90% identity prefilter. That is a real result -- an empty compatible
    set -- not a parse failure, and it must land in "none". We count them so the category is
    visible rather than arriving as an indistinguishable zero (silence is not a result).
    Any other non-numeric probability goes to FAIL. The exception is not widened to make
    the crash go away.
    """
    out = collections.defaultdict(dict)
    no_candidate = set()
    with open(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        need = {"query_id", "species", "probability_incompatible"}
        if not need.issubset(r.fieldnames or []):
            sys.exit(f"FAIL: {path} has fields {r.fieldnames}, need {sorted(need)}")
        for row in r:
            q = row["query_id"]
            if row.get("species") == "NA" and row.get("probability_incompatible") == "NA":
                no_candidate.add(q)
                out.setdefault(q, {})          # present, but with an empty candidate set
                continue
            try:
                out[q][row["species"]] = float(row["probability_incompatible"])
            except (TypeError, ValueError):
                sys.exit(f"FAIL: non-numeric probability in {path}: {row}")
    return out, no_candidate


def rate_actually_fired(cell_dir):
    """Did variable-rate ACTUALLY fire, or silently fall back to constant?

    num_references is the only sound signature. algorithm.py:143 seeds
        reference_logvals = [0, 0, 0, 0, 0]
    and appends one value per reference found in the db. VariableMismatchRate.db is a
    defaultdict(list), so an absent key returns [] without raising -> nothing is appended ->
    num_references stays 5 -> gamma = mean([0,0,0,0,0]) = 0 -> mu2 = exp(log(mu1) + 0) = mu1.
    That is the silent fallback, and it is mathematically identical to the constant algorithm.
    (command.py:137 always instantiates VariableMismatchRate; --ref_mismatch_positions only loads
    the db. There is no ConstantMismatchRate in the call path at all -- "constant" is this class
    with an empty db.)

    mu2 != mu1 is not a usable signature. Measured on a provably-constant cell, 908 of 1055 rows have mu2 != mu1,
    because exp(log(mu1) + 0) round-trips through log/exp and lands one float ULP from mu1. That
    detector reports 86% "variable fired" on a run where gamma is exactly zero.

    Returns (rows_with_real_references, rows_scored).
    """
    ao = os.path.join(cell_dir, "algorithm_output.tsv")
    if not os.path.exists(ao):
        return None
    n = fired = 0
    with open(ao) as f:
        r = csv.DictReader(f, delimiter="\t")
        if not r.fieldnames or "num_references" not in r.fieldnames:
            return None
        for row in r:
            try:
                nref = int(row["num_references"])       # "NA" on no-candidate rows -> skipped
            except (TypeError, ValueError):
                continue
            n += 1
            if nref > 5:                                 # >5 == real references were loaded
                fired += 1
    return (fired, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    expected = load_expected()
    label_map = load_label_map()
    print(f"ground truth: {len(expected):,} accessions -> canonical binomial")

    # Epithets shared across genera in the roster, where the epithet alone cannot reconcile a name.
    by_ep = collections.defaultdict(set)
    for b in set(expected.values()):
        by_ep[epithet(b)].add(collapse(b).split()[0])
    homonyms = {e for e, g in by_ep.items() if len(g) > 1}
    print(f"homonym epithets in our 434 (epithet alone cannot decide): {len(homonyms)}")

    rows = []
    for cell in sorted(glob.glob(os.path.join(args.matrix, "*__*__*"))):
        if not os.path.isdir(cell) or not os.path.exists(os.path.join(cell, "EXIT_0")):
            continue
        base = os.path.basename(cell)
        try:
            ref, rate, region = base.split("__")
        except ValueError:
            sys.exit(f"FAIL: cannot parse cell name {base}")
        out_tsv = os.path.join(cell, "unassigner_output.tsv")
        if not os.path.exists(out_tsv):
            continue
        calls, no_candidate = read_cell(out_tsv)

        universe = sorted(expected)
        n = len(universe)
        cnt = collections.Counter()
        rel_cnt = collections.Counter()
        for q in universe:
            probs = calls.get(q, {})
            # Species rank. Fold subspecies before the singleton test, else a read
            # compatible only with several subspecies of one species scores 'ambiguous'.
            compatible = sorted({collapse(s) for s, p in probs.items() if p < CUTOFF})
            e = expected[q]
            rels = [relation(s, e, homonyms) for s in compatible]
            hit = any(r != "different" for r in rels)
            for r in rels:
                rel_cnt[r] += 1
            if len(compatible) == 0:
                cnt["none"] += 1
            elif len(compatible) == 1:
                cnt["correct1" if hit else "wrong1"] += 1
            else:
                cnt["ambiguous"] += 1

        tot = cnt["correct1"] + cnt["wrong1"] + cnt["ambiguous"] + cnt["none"]
        if tot != n:
            sys.exit(f"FAIL: {base} categories sum to {tot}, not {n} -- not exhaustive")

        fired = rate_actually_fired(cell)
        fired_s = "n/a" if fired is None else f"{fired[0]}/{fired[1]}"
        if rate == "variable" and fired is not None and fired[0] == 0:
            print(f"  WARNING {base}: variable-rate requested but mu2==mu1 on every row "
                  f"-- this cell is SILENTLY CONSTANT RATE (num_references==5 signature)")

        for cat in ("correct1", "wrong1", "ambiguous", "none"):
            rows.append(dict(
                method="unassigner", reference=ref, rate=rate, threshold="hard_default_0.975",
                region=region, axis="resolution", category=cat, n=n, count=cnt[cat],
                value=round(cnt[cat] / n, 6), refs_loaded=fired_s,
                no_candidate=len(no_candidate),
                same_binomial=rel_cnt["same_binomial"],
                same_epithet_only=rel_cnt["same_epithet_only"],
                different=rel_cnt["different"],
            ))
        print(f"  {ref:14s} {rate:8s} {region:10s} "
              f"correct={cnt['correct1']:3d} wrong={cnt['wrong1']:3d} "
              f"amb={cnt['ambiguous']:3d} none={cnt['none']:3d} (no-cand {len(no_candidate):3d})  "
              f"(reconciled by epithet: {rel_cnt['same_epithet_only']})  vrate-fired: {fired_s}")

    if not rows:
        sys.exit("FAIL: no complete cells found")

    fields = list(rows[0].keys())
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {args.out}  ({len(rows):,} rows, {len(rows)//4} cells)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
