#!/usr/bin/env python
"""Join the pipeline's outputs into the two row tables the figures draw.

    python build_rows.py <run_dir> <rank_dir> <nearest_tsv> <occurrences_tsv> <out_dir>

Two tables, because the figures ask two different questions and a single wide table would place
columns that are not on the same denominator side by side.

`rows_by_silva_genus.tsv` -- one row per genus SILVA v138.2 assigns at stage 1, which is the label
the published study reports. Each row carries how deep the workflow then carried those
variants. The row set is therefore the before state and the columns the after state, which is what makes
the plate a before-and-after rather than two unrelated panels.

`rows_by_nearest_genus.tsv` -- one row per genus of the nearest described relative, over the
undescribed candidates alone. Rows here are not the rows above: an undescribed lineage has no genus
of its own, so the genus it sits next to is the only row key available.

Nothing is imputed. A feature SILVA left without a genus is grouped under its own row rather than
dropped, because dropping it would quietly raise every percentage on the plate.
"""
import argparse
import collections
import csv
import os
import sys

sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import paths  # noqa: E402

from classify_features_by_rank import OUTCOMES, UNDESCRIBED, outcome_label  # noqa: E402

NO_GENUS = "(no SILVA genus call)"


def read(path, key=None):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r[key]: r for r in rows} if key else rows


def quantile(sorted_vals, q):
    """Linear-interpolated quantile, matching pandas' default so the two agree if compared."""
    if not sorted_vals:
        return None
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = (len(sorted_vals) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (pos - lo)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir")
    ap.add_argument("rank_dir")
    ap.add_argument("nearest_tsv")
    ap.add_argument("occurrences_tsv")
    ap.add_argument("out_dir")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    stage1 = read(os.path.join(a.run_dir, "stage1_all.tsv"), key="feature")
    stage2 = read(os.path.join(a.run_dir, "stage2", "stage2_summary.tsv"), key="query_id")
    ranks = read(os.path.join(a.rank_dir, "feature_rank_calls.tsv"), key="feature")
    nearest = read(a.nearest_tsv, key="feature")
    occ = read(a.occurrences_tsv, key="feature")

    # Every rank-called feature must be an in-family feature stage 1 admitted, and must carry an
    # occurrence row. A missing key here is a broken join, not an absent result.
    missing = [f for f in ranks if f not in stage1]
    if missing:
        sys.exit(f"FATAL: {len(missing)} rank-called features are absent from stage 1, e.g. "
                 f"{missing[:3]}. The two tables are not from one run.")
    missing = [f for f in ranks if f not in occ]
    if missing:
        sys.exit(f"FATAL: {len(missing)} rank-called features have no occurrence row, e.g. "
                 f"{missing[:3]}.")
    print(f"joined: stage1 {len(stage1)}, stage2 {len(stage2)}, rank calls {len(ranks)}, "
          f"nearest {len(nearest)}, occurrences {len(occ)}")

    # ---------------------------------------------------------------- table 1, by SILVA genus
    # `stage1_classify.R` writes the literal string "NA" where the naive Bayesian classifier left a
    # rank unassigned, because R's write.table renders NA that way. Reading it as a genus name puts
    # a row called "NA" on the plate, which is a missing value wearing a taxon's clothes. Both the
    # empty string and the literal are folded to one declared label.
    by_genus = collections.defaultdict(list)
    for feat, r in ranks.items():
        raw = (stage1[feat]["genus"] or "").strip()
        g = NO_GENUS if raw in ("", "NA") else raw
        by_genus[g].append(feat)

    rows1 = []
    for g in sorted(by_genus):
        feats = sorted(by_genus[g])
        n = len(feats)
        counts = collections.Counter(ranks[f]["outcome"] for f in feats)
        named = collections.Counter(ranks[f]["species"] for f in feats
                                    if ranks[f]["outcome"] == "species" and ranks[f]["species"])
        # The compatible set returned for the modal ambiguous feature of this genus. Stage 2 lists a
        # set's members in no fixed order, so each set is keyed on its sorted members, and the
        # count is of features holding that set in any order.
        sets = collections.Counter(
            "|".join(sorted(m.strip() for m in stage2[f]["compatible_species"].split("|") if m.strip()))
            for f in feats
            if f in stage2 and stage2[f]["call"] == "ambiguous"
            and ranks[f]["outcome"] in ("genus", "family"))
        occs = sum(int(occ[f]["n_occurrences"]) for f in feats)
        row = {"silva_genus": g, "n_features": n, "n_occurrences": occs,
               "n_species_named": counts["species"],
               "pct_species_named": round(100.0 * counts["species"] / n, 2),
               "top_species": named.most_common(1)[0][0] if named else "",
               "top_species_n": named.most_common(1)[0][1] if named else 0,
               "n_distinct_species_named": len(named),
               "modal_compatible_set": sets.most_common(1)[0][0] if sets else "",
               "modal_compatible_set_n": sets.most_common(1)[0][1] if sets else 0}
        for o in OUTCOMES:
            row[f"n_{o}"] = counts[o]
        rows1.append(row)
        # Exhaustiveness, per row, so a miscount cannot hide inside a genus.
        #
        # The message names the outcomes the declared list leaves uncovered. Reporting
        # `sum(counts.values())` instead would count every feature and therefore equal n in exactly
        # the case that trips this guard, so the failure would read "sum to N, not N" and hide its
        # own cause.
        covered = sum(counts[o] for o in OUTCOMES)
        if covered != n:
            undeclared = {o: c for o, c in counts.items() if o not in OUTCOMES}
            sys.exit(f"FATAL: the declared outcomes cover {covered} of {n} features for {g}. "
                     f"Outcomes absent from OUTCOMES: {undeclared or '(none)'}. An outcome the "
                     f"declared list omits is dropped from every column.")

    # The header comes from the declared schema, never from rows[0]. Taking it from the first row
    # destroys the header exactly when the table is empty, and silently drops any key a later row
    # carries that the first does not.
    FIELDS1 = ["silva_genus", "n_features", "n_occurrences", "n_species_named", "pct_species_named",
               "top_species", "top_species_n", "n_distinct_species_named", "modal_compatible_set",
               "modal_compatible_set_n"] + [f"n_{o}" for o in OUTCOMES]
    for r in rows1:
        if set(r) != set(FIELDS1):
            sys.exit(f"FATAL: row {r.get('silva_genus')!r} does not match the declared schema; "
                     f"extra {sorted(set(r) - set(FIELDS1))}, missing {sorted(set(FIELDS1) - set(r))}")
    p1 = os.path.join(a.out_dir, "rows_by_silva_genus.tsv")
    with open(p1, "w", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS1, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows1, key=lambda r: -r["n_features"]))
    print(f"wrote {p1}  ({len(rows1)} genus rows)")

    # ---------------------------------------------------------------- table 2, undescribed only
    und = [f for f, r in ranks.items() if r["outcome"] in UNDESCRIBED]
    print(f"undescribed candidates: {len(und)}")
    no_near = [f for f in und if f not in nearest]
    if no_near:
        sys.exit(f"FATAL: {len(no_near)} undescribed candidates have no nearest-relative row, e.g. "
                 f"{no_near[:3]}. Every candidate was measured against the reference in stage 3, so "
                 f"a missing row is a broken join, not an unmeasured feature.")

    by_near = collections.defaultdict(list)
    for f in und:
        by_near[nearest[f]["nearest_genus"] or "(not attributable)"].append(f)

    rows2 = []
    for g in sorted(by_near):
        feats = sorted(by_near[g])
        idents = sorted(float(nearest[f]["identity_to_type_strain"]) for f in feats)
        tiers = collections.Counter(nearest[f]["tier"] for f in feats)
        attributable = tiers["within"] + tiers["below"]
        total = attributable + tiers["entangled"]
        species = collections.Counter(nearest[f]["nearest_species"] for f in feats
                                      if nearest[f]["nearest_species"])
        rows2.append({
            "nearest_genus": g,
            "n_undescribed": len(feats),
            "n_occurrences": sum(int(occ[f]["n_occurrences"]) for f in feats),
            "identity_median": round(quantile(idents, 0.50), 2),
            "identity_lowest_decile": round(quantile(idents, 0.10), 2),
            "identity_min": round(idents[0], 2),
            "attributable_features": attributable,
            "abstained_features": tiers["entangled"],
            "attributable_pct": round(100.0 * attributable / total, 1) if total else 0.0,
            "top_nearest_species": species.most_common(1)[0][0] if species else "",
            "top_nearest_species_n": species.most_common(1)[0][1] if species else 0,
            "n_distinct_nearest_species": len(species),
        })

    FIELDS2 = ["nearest_genus", "n_undescribed", "n_occurrences", "identity_median",
               "identity_lowest_decile", "identity_min", "attributable_features",
               "abstained_features", "attributable_pct", "top_nearest_species",
               "top_nearest_species_n", "n_distinct_nearest_species"]
    for r in rows2:
        if set(r) != set(FIELDS2):
            sys.exit(f"FATAL: row {r.get('nearest_genus')!r} does not match the declared schema")
    p2 = os.path.join(a.out_dir, "rows_by_nearest_genus.tsv")
    with open(p2, "w", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS2, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows2, key=lambda r: -r["n_undescribed"]))
    print(f"wrote {p2}  ({len(rows2)} nearest-genus rows)")

    # ---------------------------------------------------------------- the corpus-level accounting
    total = len(ranks)
    counts = collections.Counter(r["outcome"] for r in ranks.values())
    p3 = os.path.join(a.out_dir, "outcome_totals.tsv")
    with open(p3, "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["outcome", "reader_label", "n_features", "pct_of_in_family"])
        for o in OUTCOMES:
            w.writerow([o, outcome_label(o), counts[o], f"{100.0 * counts[o] / total:.2f}"])
    print(f"wrote {p3}")
    for o in OUTCOMES:
        print(f"  {o:>22s}  {counts[o]:>7d}  {100.0 * counts[o] / total:>6.2f} %  "
              f"{outcome_label(o)}")


if __name__ == "__main__":
    main()
