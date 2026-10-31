#!/usr/bin/env python3
"""B4. The one comparison table. Every row carries its full invocation.

Labelling Unassigner columns by tau alone ("un_res_0.9865") destroys the rate and rule-out
dimensions, so 0.357/0.740 reads as the declared variable-rate soft operating point when it is the
hard constant-rate cell. A threshold column left empty leaves the configuration surviving only in a
filename. Here `config` names the tool and its exact documented invocation, and nothing renders from
anywhere else.

The rule-out cutoff is the publisher's. unassign makes no binary call. It reports
probability_incompatible per (query, candidate) and leaves the decision to the caller. That vacuum
is what produced tau=0.9865 as a fill-in. The authors state their own cutoff, in their
own Unassigner-vs-DADA2 comparison - the same comparison this table is:

    "In the Unassigner, an ASV was marked as compatible with a named species if the rule-out
     probability was less than 0.5. This threshold was picked due to the bimodal distribution of
     the probabilities with peaks around 0 and 1 (Fig. S4)."   - Tanes 2024, p.5

so compatible <=> probability_incompatible < 0.5, cited. Candidates are pre-filtered by vsearch at
>90% identity (--id 0.9); any species absent from the output is ruled out by construction.

Common query subset. dada2::assignSpecies hard-errors on non-ACGT queries, so ambiguous queries are
excluded rather than stripped (stripping shortens the sequence, and an exact substring match would
then mean something different). Every method is scored on the same ACGT-only subset per level, and
n is carried per row. A comparison on different query sets is not a comparison, for the same reason
a comparison on different references is not one. On the false-novelty axis the scored queries are
also restricted to the non-type benchmark, each expected to be the species unified_score.py reads
from validation/conspecific_benchmark.tsv, so a query from a type-material or quarantined assembly
leaves every method's denominator alike.
"""
from __future__ import annotations

import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths  # noqa: E402
import unified_score as us  # noqa: E402

CL = paths.CLASSIFIER_OUT
B2 = os.environ.get("LTDB_MATRIX_OUT", os.path.expanduser("~/b2_out_local"))  # the campaign root
B3 = os.path.join(CL, "b3")
OUT = os.path.join(CL, "b4"); os.makedirs(OUT, exist_ok=True)

LEVELS = ["full_length", "V1-V2", "V1-V3", "V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V6"]
CUTOFF = 0.5          # Tanes 2024 p.5. Cited, not derived. Do not tune.
AMB = re.compile(r"[^ACGTacgt]")

CONFIG = {
    ("UNASSIGNER", "hard"): "unassign; min_id default 0.975 (hard), constant-rate (Tanes 2024 default)",
    ("UNASSIGNER", "soft"): "unassign --soft_threshold; min_id default 0.991 (soft), constant-rate (Tanes 2024 default)",
}


def query_fp(axis, lvl):
    if axis == "resolution":
        return (os.path.join(CL, "db", "unassigner_species.fasta") if lvl == "full_length"
                else os.path.join(CL, "regions", f"{lvl}.fasta"))
    return (os.path.join(CL, "validation", "family_conspecifics.fasta") if lvl == "full_length"
            else os.path.join(CL, "validation", "conspecific_regions", f"{lvl}.fasta"))


def acgt_ids(fp):
    """Query ids whose sequence is ACGT-only: the subset every method can be scored on."""
    keep, qid, buf = set(), None, []
    def flush():
        if qid and not AMB.search("".join(buf)):
            keep.add(qid)
    for line in open(fp):
        if line.startswith(">"):
            flush()
            qid = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    flush()
    return keep


def expected_map(axis, fp, acc2sp):
    """query_id -> expected species: the type strain's own on the resolution axis, and on the
    false-novelty axis the benchmark's, for the benchmark's queries only."""
    out = {}
    for line in open(fp):
        if not line.startswith(">"):
            continue
        qid = line[1:].split(None, 1)[0]
        e = acc2sp.get(qid) if axis == "resolution" else us.expected_for(axis, qid)
        if e or axis == "resolution":
            out[qid] = e
    return out


def unassigner_sets(fp, acc2sp):
    """query_id -> set of canonical species not ruled out (probability_incompatible < 0.5)."""
    sets = collections.defaultdict(set)
    seen = set()
    with open(fp) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            q = r["query_id"]
            seen.add(q)
            try:
                p = float(r["probability_incompatible"])
            except (TypeError, ValueError):
                continue                      # "NA" = not evaluated = ruled out by construction
            if p < CUTOFF:
                sp = acc2sp.get(r["typestrain_id"])
                if sp:
                    sets[q].add(sp)
    return sets, seen


def main():
    acc2sp = {r["accession"]: r["species_binomial"]
              for r in csv.DictReader(open(f"{CL}/canonical_species.tsv"), delimiter="\t")}

    rows = []

    def emit(method, config, lvl, axis, n, metric, value, note=""):
        rows.append(dict(method=method, config=config, level=lvl, axis=axis, n=n,
                         metric=metric, value=f"{value:.4f}", note=note))

    def score(method, config, lvl, axis, sets, universe):
        """sets: query -> compatible species set. universe: the scored query ids."""
        exp = expected_map(axis, query_fp(axis, lvl), acc2sp)
        if axis == "falsenovelty":
            universe = {q for q in universe if q in exp}
        n = len(universe)
        if not n:
            return
        size = {q: len(sets.get(q, set())) for q in universe}
        if axis == "resolution":
            # Four exhaustive outcomes, asserted to sum to n, because a failure mode outside the
            # declared set is invisible. Correct-singleton, ambiguous and no-call alone are not
            # exhaustive: a method can name exactly one species and be wrong. IDTAXA returns one
            # label and is therefore never "ambiguous", so its error rate falls into no category and
            # leaves the figure. DADA2 sums to 100% incidentally, a type strain exact-matching
            # itself, so size==1 implies correct for it alone. The assertion below is what holds the
            # four together.
            correct1 = sum(1 for q in universe if size[q] == 1 and exp.get(q) in sets.get(q, set()))
            wrong1 = sum(1 for q in universe if size[q] == 1 and exp.get(q) not in sets.get(q, set()))
            amb = sum(1 for q in universe if size[q] >= 2)
            none = sum(1 for q in universe if size[q] == 0)
            if correct1 + wrong1 + amb + none != n:
                sys.exit(f"FAIL: {method}/{lvl}/{axis} outcomes {correct1}+{wrong1}+{amb}+{none} "
                         f"!= n={n}; the categories are not exhaustive and a failure mode is hidden")
            emit(method, config, lvl, axis, n, "resolution_correct_singleton", correct1 / n)
            emit(method, config, lvl, axis, n, "called_one_but_wrong", wrong1 / n)
            emit(method, config, lvl, axis, n, "ambiguous_2plus", amb / n)
            emit(method, config, lvl, axis, n, "no_call", none / n)
            emit(method, config, lvl, axis, n, "expected_in_set",
                 sum(1 for q in universe if exp.get(q) in sets.get(q, set())) / n)
        else:
            # Four exhaustive outcomes again. A conspecific is a known species, so "assigned to the
            # wrong species" is a distinct failure from "called novel" and from "ambiguous". Omitting
            # it would hide misassignment the same way omitting called_one_but_wrong hid IDTAXA's
            # error rate on the resolution axis.
            none = sum(1 for q in universe if size[q] == 0)
            correct1 = sum(1 for q in universe if size[q] == 1 and exp.get(q) in sets.get(q, set()))
            wrong1 = sum(1 for q in universe if size[q] == 1 and exp.get(q) not in sets.get(q, set()))
            amb = sum(1 for q in universe if size[q] >= 2)
            if none + correct1 + wrong1 + amb != n:
                sys.exit(f"FAIL: {method}/{lvl}/{axis} outcomes {none}+{correct1}+{wrong1}+{amb} "
                         f"!= n={n}; the categories are not exhaustive and a failure mode is hidden")
            emit(method, config, lvl, axis, n, "false_novelty", none / n)
            emit(method, config, lvl, axis, n, "assigned_correct_singleton", correct1 / n)
            emit(method, config, lvl, axis, n, "misassigned_singleton", wrong1 / n)
            emit(method, config, lvl, axis, n, "ambiguous_2plus", amb / n)
            emit(method, config, lvl, axis, n, "expected_in_set",
                 sum(1 for q in universe if exp.get(q) in sets.get(q, set())) / n)

    # ---------------------------------------------------------------- Unassigner (2 configs)
    for cfg in ("hard", "soft"):
        for axis in ("resolution", "falsenovelty"):
            for lvl in LEVELS:
                fp = os.path.join(B2, cfg, axis, lvl, "out", "unassigner_output.tsv")
                if not os.path.exists(fp):
                    print(f"  MISSING unassigner {cfg}/{axis}/{lvl}")
                    continue
                keep = acgt_ids(query_fp(axis, lvl))
                sets, seen = unassigner_sets(fp, acc2sp)
                # Queries with no row at all had no candidate >90% -> every species ruled out.
                universe = keep
                score("UNASSIGNER", CONFIG[("UNASSIGNER", cfg)], lvl, axis, sets, universe)

    # ---------------------------------------------------------------- DADA2 / IDTAXA
    for method, fp in (("DADA2", f"{B3}/dada2/dada2_raw.tsv"),
                       ("IDTAXA", f"{B3}/idtaxa/idtaxa_raw.tsv")):
        if not os.path.exists(fp):
            print(f"  MISSING {method} raw table")
            continue
        raw = collections.defaultdict(dict)
        cfgs = {}
        for r in csv.DictReader(open(fp), delimiter="\t"):
            key = (r["axis"], r["level"])
            cfgs[key] = r["config"]
            s = set()
            if r["matched"]:
                if method == "DADA2":
                    # dada2::assignSpecies builds its two columns with different keep values:
                    #     mapHits(hits, refs = genus,   keep = 1)      -> NA once matches span >1 genus
                    #     mapHits(hits, refs = species, keep = keep)   -> keeps every epithet
                    # so a multi-genus match returns Genus=NA and Species="a/b/c", and b3_dada2.R's
                    # paste(gn, sp) yields "NA a/b/c". Those rows have size >= 2, so the four
                    # outcomes still land correctly (a multi-genus match is ambiguous) - only the
                    # set contents are unusable, which affects expected_in_set alone.
                    #
                    # The trap. Where the matched species share an epithet, unique(species)
                    # collapses to one, giving Genus=NA and Species="kimchii" with no "/". That is
                    # size==1, so it scores as a singleton misassignment while being ambiguous. It
                    # is live in this reference: 19 epithets are used by more than one genus, with
                    # kimchii spanning Companilactobacillus, Dellaglioa and Leuconostoc, and apis
                    # and pabuli spanning three each. It measures 0 rows on this query set only
                    # because no query exact-matches a homonym pair. FAIL rather than miscount.
                    g, sp = r["matched"].split(" ", 1)
                    if g == "NA" and "/" not in sp:
                        sys.exit(
                            f"FAIL: DADA2 {r['axis']}/{r['level']} query {r['query_id']}: "
                            f"matched={r['matched']!r}. Genus=NA with a single epithet is the "
                            f"homonym collapse - dada2 matched >=2 species sharing that epithet and "
                            f"reported one. Scoring it as a singleton would call an AMBIGUOUS result "
                            f"a MISASSIGNMENT. Recover the matched reference ids before scoring.")
                    s = {f"{g} {x}" for x in sp.split("/")}
                else:
                    s = {r["matched"]}
            raw[key][r["query_id"]] = s
        for (axis, lvl), sets in raw.items():
            keep = acgt_ids(query_fp(axis, lvl)) & set(sets)
            score(method, cfgs[(axis, lvl)], lvl, axis, sets, keep)

    fp = os.path.join(OUT, "comparison.tsv")
    with open(fp, "w") as f:
        w = csv.DictWriter(f, fieldnames=["method", "config", "level", "axis", "n", "metric",
                                          "value", "note"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {fp}  rows={len(rows)}")
    miss = [r for r in rows if not r["config"]]
    if miss:
        sys.exit(f"FAIL: {len(miss)} row(s) carry no config - a number with no invocation")
    print("  PASS: every row carries method + config + level + axis + n.")


if __name__ == "__main__":
    main()
