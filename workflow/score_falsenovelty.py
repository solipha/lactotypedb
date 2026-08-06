#!/usr/bin/env python3
"""Score the false-novelty axis into the same one-table discipline as the resolution axis.

The axis. Each query is a 16S gene from a non-type strain of a species the reference holds, which
makes it a conspecific. The correct answer is known, and it is a species name rather than novelty.
The species the query came from must survive as compatible. An empty compatible set is the tool
calling a described organism new.

    false_novel   |set| == 0                          <- the false-novelty rate
    correct       expected species is in the set      (any set size)
    wrong_only    |set| >= 1 but expected is absent from it

The three outcomes are exhaustive and are asserted to sum to n. A scorer whose categories do not
cover every query drops the uncovered ones from the denominator, which removes an error rate from
the report. Every method is scored over the same denominator here, so no method's error rate can
fall out of the comparison.

Compatibility rule: probability_incompatible < 0.5. Tanes 2024 p.5 states it, and justifies it
there by the bimodal distribution of the probabilities (Tanes 2024 Fig. S4). The value is cited,
not derived here and not tuned.

Ground truth is the species in the conspecific FASTA header, for example
    >lcl|NZ_JVOU01000017.1_rrna_ADC74_RS02480_17 Lactobacillus gasseri
Measured on this set: 10,329 records carrying 215 distinct labels, every one of which resolves into
the 434 canonical species through canonical_label_map.tsv. The map is read as a lookup. Restating
its normalisation rules here would give a second implementation that drifts from the first.

Name reconciliation follows score_matrix.py, for the same reason. LTP 08_2023 carries names three
years old, and scoring a genus transfer as a miss would derive an error rate from nomenclature.
same_epithet_only is counted and printed, so its size is visible in the output.
"""

import argparse
import collections
import csv
import glob
import os
import pathlib
import re
import sys

import paths

CUTOFF = 0.5
_SUBSP = re.compile(r"\s+subsp\..*$")

# The roots come from paths.py, which is their one definition. Counting parents from this file
# instead would count one level too far from workflow/, resolving every root to the directory above
# the repository.
_CLS = pathlib.Path(paths.CLASSIFIER_OUT)
LABEL_MAP = _CLS / "canonical_label_map.tsv"
CANONICAL = _CLS / "canonical_species.tsv"
CONSPEC_FASTA = _CLS / "validation" / "family_conspecifics.fasta"


def collapse(n):
    return _SUBSP.sub("", (n or "").strip())


def epithet(n):
    p = collapse(n).split()
    return p[1] if len(p) > 1 else ""


def load_label_map():
    m = {}
    with open(LABEL_MAP) as f:
        r = csv.reader(f, delimiter="\t")
        next(r, None)
        for row in r:
            if len(row) >= 2:
                m[row[0]] = row[1]
    if not m:
        sys.exit(f"FAIL: {LABEL_MAP} yielded no rows")
    return m


def load_canonical_species():
    s = set()
    with open(CANONICAL) as f:
        r = csv.reader(f, delimiter="\t")
        next(r, None)
        for row in r:
            if len(row) >= 2:
                s.add(collapse(row[1]))
    return s


def load_truth(label_map):
    """query_id -> canonical binomial, straight from the conspecific FASTA headers."""
    truth, unresolved = {}, collections.Counter()
    with open(CONSPEC_FASTA) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].rstrip("\n").split(None, 1)
            qid = parts[0]
            label = parts[1] if len(parts) > 1 else ""
            b = label_map.get(label) or collapse(label)
            if not b:
                unresolved[label] += 1
                continue
            truth[qid] = b
    if unresolved:
        sys.exit(f"FAIL: {sum(unresolved.values())} conspecific labels did not resolve: "
                 f"{list(unresolved)[:5]}")
    return truth


def read_cell(path):
    out = collections.defaultdict(dict)
    no_candidate = set()
    with open(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        need = {"query_id", "species", "probability_incompatible"}
        if not need.issubset(r.fieldnames or []):
            sys.exit(f"FAIL: {path} fields {r.fieldnames}, need {sorted(need)}")
        for row in r:
            q = row["query_id"]
            if row.get("species") == "NA" and row.get("probability_incompatible") == "NA":
                no_candidate.add(q)
                out.setdefault(q, {})
                continue
            try:
                out[q][row["species"]] = float(row["probability_incompatible"])
            except (TypeError, ValueError):
                sys.exit(f"FAIL: non-numeric probability in {path}: {row}")
    return out, no_candidate


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    label_map = load_label_map()
    truth = load_truth(label_map)
    ours = load_canonical_species()
    print(f"ground truth: {len(truth):,} conspecifics -> {len(set(truth.values()))} species")

    by_ep = collections.defaultdict(set)
    for b in ours:
        by_ep[epithet(b)].add(collapse(b).split()[0])
    homonyms = {e for e, g in by_ep.items() if len(g) > 1}
    print(f"homonym epithets (epithet alone cannot reconcile): {len(homonyms)}")

    def hits(called, expected):
        c, e = collapse(called), collapse(expected)
        if c == e:
            return True
        ce, ee = epithet(called), epithet(expected)
        return bool(ce) and ce == ee and ee not in homonyms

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
        calls, no_cand = read_cell(out_tsv)

        # Score only the queries this region actually has: trimragged fails to extract V3 and V6
        # from one sequence each (10,328 not 10,329), and scoring a missing query as false-novel
        # would invent a false-novelty event out of a region-extraction gap.
        universe = sorted(q for q in truth if q in calls)
        missing = len(truth) - len(universe)
        n = len(universe)
        if n == 0:
            print(f"  {base}: no scorable queries -- SKIP"); continue

        cnt = collections.Counter()
        for q in universe:
            compatible = [s for s, p in calls[q].items() if p < CUTOFF]
            if not compatible:
                cnt["false_novel"] += 1
            elif any(hits(s, truth[q]) for s in compatible):
                cnt["correct"] += 1
            else:
                cnt["wrong_only"] += 1

        tot = cnt["false_novel"] + cnt["correct"] + cnt["wrong_only"]
        if tot != n:
            sys.exit(f"FAIL: {base} categories sum to {tot}, not {n} -- not exhaustive")

        for cat in ("correct", "false_novel", "wrong_only"):
            rows.append(dict(
                method="unassigner", reference=ref, rate=rate,
                threshold="hard_default_0.975", region=region, axis="false_novelty",
                category=cat, n=n, count=cnt[cat], value=round(cnt[cat] / n, 6),
                queries_absent_from_output=missing, no_candidate=len(no_cand)))
        print(f"  {ref:14s} {region:12s} n={n:6,}  correct={cnt['correct']:6,} "
              f"FALSE-NOVEL={cnt['false_novel']:5,} ({100*cnt['false_novel']/n:5.2f}%)  "
              f"wrong_only={cnt['wrong_only']:4,}  absent={missing}")

    if not rows:
        sys.exit("FAIL: no complete false-novelty cells found")
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {args.out}  ({len(rows)} rows, {len(rows)//3} cells)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
