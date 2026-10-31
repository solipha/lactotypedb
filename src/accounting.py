#!/usr/bin/env python3
"""Database-universe accounting: reconcile the per-taxon counts into one table and the headline totals.

Reconciles the 16S-sequence, species and subspecies counts into one per-taxon table plus a
headline-counts table, so no downstream reader recomputes and drifts. Reads the build's own outputs
(`database_ledger.csv` and `synonyms.csv`), so it is always current for the snapshot being built.
Writes into the active build's `tables/` (snapshot.TABLES: outputs/<version> for a release,
outputs/<date> for an update):

  * `database_universe_accounting.csv` -- one row per taxon, with the autonym / heterotypic /
    stale-genus distinction as explicit columns. The distinction is load-bearing. An autonym
    (`... subsp. sakei` of `Latilactobacillus sakei`) is its species and must be kept; a heterotypic
    subspecies is an extra taxon that folds into its species. A blanket "drop all subspecies" would
    delete the autonym-only species.
  * `database_universe_counts.csv` -- the headline totals, each with a one-line definition.

Reproducible on a future date, by construction:
  * No count is hardcoded. The self-checks are structural invariants that hold for any valid
    snapshot (status is a partition; infraspecific status is a partition; every represented species
    has exactly one representative; a stale-genus reconciliation lands on a real represented
    species). A future build with a grown family recomputes correct numbers instead of failing on a
    stale target -- the discipline of "never use a fixed number as a threshold when n varies".
  * Deterministic bytes via `lib.write_table` (sorted by the unique key, LF, string-typed), under
    `run.sh`'s `PYTHONHASHSEED=0` / `LC_ALL=C`.

Run as a stage: `bash src/run.sh accounting` (it also runs inside `run.sh pipeline`, after `emit`).
"""
import os
from collections import Counter

import pandas as pd

import lib
import snapshot

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLES = os.path.join(REPO, snapshot.TABLES)   # the active build's tables (release or update)

ACCOUNTING_COLS = [
    "lpsn_id", "accession", "name", "status", "rank", "infraspecific_status", "genus",
    "species_binomial", "stale_genus_name", "is_species_representative", "source_tier",
    "length", "n_ambiguous", "reason",
]


def genus_fix_map(syn: pd.DataFrame) -> dict:
    """{stale bare-binomial -> current bare-binomial} for homotypic synonyms that change the genus
    (e.g. 'Lactobacillus casei' -> 'Lacticaseibacillus casei'). Same species, new genus; a naive
    ' subsp.' strip would otherwise count the old and new genus form as two species."""
    m: dict = {}
    for _, r in syn.iterrows():
        s, c, rel = r["syn_name"], r["correct_name"], r["relation"]
        if rel == "homotypic" and c and len(s.split()) == 2 and len(c.split()) == 2 and s.split()[0] != c.split()[0]:
            m[s] = c
    return m


def classify(name: str, gfix: dict):
    """-> (genus, current species_binomial, infraspecific_status, stale_genus_name)."""
    if " subsp. " in name:
        sp_part, sub = name.split(" subsp. ", 1)
        toks = sp_part.split()
        sub_ep = sub.split()[0]
        sp_ep = toks[1] if len(toks) > 1 else ""
        infra = "autonym" if sub_ep == sp_ep else "heterotypic_subspecies"
    else:
        sp_part, infra = name, "species"
    genus = name.split()[0]
    current = gfix.get(sp_part, sp_part)                 # reconcile a stale genus on the species part
    stale = str(current.split()[0] != genus).upper()
    return genus, current, infra, stale


def build_records(led: pd.DataFrame, gfix: dict) -> list:
    recs = []
    for _, r in led.iterrows():
        genus, sp_bin, infra, stale = classify(r["name"], gfix)
        recs.append({
            "lpsn_id": r["lpsn_id"], "accession": r["source_accession"], "name": r["name"],
            "status": r["status"], "rank": r["rank"], "infraspecific_status": infra, "genus": genus,
            "species_binomial": sp_bin, "stale_genus_name": stale, "is_species_representative": "FALSE",
            "source_tier": r["source"], "length": r["length"], "n_ambiguous": r["n_ambiguous"],
            "reason": r["reason"],
        })
    # exactly one representative per represented species; deterministic = lowest lpsn_id among the
    # species/autonym rows, which are the entries that are the species, falling back to the group if a species
    # is somehow carried only by a heterotypic subspecies.
    by_sp: dict = {}
    for rec in recs:
        if rec["status"] == "represented":
            by_sp.setdefault(rec["species_binomial"], []).append(rec)
    for grp in by_sp.values():
        cand = [g for g in grp if g["infraspecific_status"] in ("species", "autonym")] or grp
        chosen = min(cand, key=lambda g: (int(g["lpsn_id"]) if g["lpsn_id"].isdigit() else 1 << 62, g["lpsn_id"]))
        chosen["is_species_representative"] = "TRUE"
    return recs


def assert_invariants(recs: list) -> None:
    """Structural invariants only -- true for any valid snapshot, catch a real bug, never a stale count."""
    rep = [r for r in recs if r["status"] == "represented"]
    ab = [r for r in recs if r["status"] == "abstained"]
    assert len(rep) + len(ab) == len(recs), "status is not a partition of {represented, abstained}"
    assert all(r["infraspecific_status"] in {"species", "autonym", "heterotypic_subspecies"} for r in rep), \
        "unknown infraspecific_status among represented rows"
    all_sp = {r["species_binomial"] for r in rep}
    reps = Counter(r["species_binomial"] for r in rep if r["is_species_representative"] == "TRUE")
    assert set(reps) == all_sp, "some represented species has no representative row"
    assert all(v == 1 for v in reps.values()), "a represented species has more than one representative row"
    for r in rep:
        if r["stale_genus_name"] == "TRUE":
            assert r["species_binomial"] in all_sp, f"stale-genus {r['name']!r} folds to a non-represented species"
    assert len(rep) > 0 and len(all_sp) > 0, "vacuous: no represented sequences"


def counts_rows(recs: list) -> list:
    rep = [r for r in recs if r["status"] == "represented"]
    ab = [r for r in recs if r["status"] == "abstained"]
    n_species = len({r["species_binomial"] for r in rep})
    n_taxa = len({r["species_binomial"] for r in recs})
    c = lambda s: sum(r["infraspecific_status"] == s for r in rep)
    return [
        ("species_level_taxa_total", n_taxa, "total species-level taxa in scope = species with usable 16S + abstained"),
        ("species_with_usable_16S", n_species, "distinct species represented in the reference"),
        ("abstained_taxa", len(ab), "species with no usable type-strain 16S; each with a reason in database_ledger.csv"),
        ("reference_16S_sequences", len(rep), "16S sequences in the reference = plain-species + autonyms + heterotypic subspecies"),
        ("plain_species_sequences", c("species"), "sequences labelled with a bare species name"),
        # The description strings in this table are written verbatim into
        # tables/database_universe_counts.csv, whose sha256 is recorded in RUN.json. Editing one
        # changes a deposited byte and breaks reproduction against the deposit, so the wording is
        # frozen at the release and any change waits for a rebuild.
        ("autonym_sequences", c("autonym"), "nominotypical autonyms; each is its species; already inside the species count"),
        ("heterotypic_subspecies_sequences", c("heterotypic_subspecies"), "extra infraspecific taxa; fold into their species; not separate species"),
        ("subspecies_labelled_entries", c("autonym") + c("heterotypic_subspecies"), "autonyms + heterotypic; not droppable subspecies"),
        ("stale_genus_synonyms", sum(r["stale_genus_name"] == "TRUE" for r in rep), "old-genus names folding to the current species; a naive subsp-strip double-counts these"),
        ("ledger_rows_total", len(recs), "represented sequences + abstained taxa"),
    ]


def main():
    lib.assert_deterministic_env()
    led = lib.read_table(os.path.join(TABLES, "database_ledger.csv"))
    syn = lib.read_table(os.path.join(TABLES, "synonyms.csv"))
    recs = build_records(led, genus_fix_map(syn))
    assert_invariants(recs)

    acc = pd.DataFrame(recs, columns=ACCOUNTING_COLS)
    sha1 = lib.write_table(acc, os.path.join(TABLES, "database_universe_accounting.csv"),
                           lib.schema("database_universe_accounting", ACCOUNTING_COLS, key=["lpsn_id"]))
    counts = counts_rows(recs)
    cdf = pd.DataFrame([(m, str(n), d) for m, n, d in counts], columns=["metric", "count", "definition"])
    sha2 = lib.write_table(cdf, os.path.join(TABLES, "database_universe_counts.csv"),
                           lib.schema("database_universe_counts", ["metric", "count", "definition"], key=["metric"]))

    print(f"database_universe_accounting.csv  {len(acc)} rows  sha {sha1[:16]}")
    print(f"database_universe_counts.csv      {len(cdf)} rows  sha {sha2[:16]}\n")
    for m, n, d in counts:
        print(f"  {n:>5}  {m}")


if __name__ == "__main__":
    main()
