#!/usr/bin/env python
"""Whether a novelty candidate's nearest described relative pins it to one genus.

A candidate is compatible with no described species by definition, so it has no genus of its own.
The genus of its nearest described type strain is the only attribution available, and it is only
usable where that neighbourhood resolves cleanly at the amplicon region in hand.

Clean means one genus at this region. The nearest species either separates from every other species
at the region, or it sits in a collapse group whose members all belong to one genus. Either way the
genus is pinned. A group spanning two or more genera pins nothing, and the candidate abstains.

An abstention is reported as an outcome in its own right. A low attributable share for a
neighbourhood measures what the region can resolve there. Reporting the majority genus instead would
put a name on evidence that does not carry one.

Collapse groups exist per region, and only for the regions the release deposits. A region with no
group table cannot be shown to have a clean neighbourhood, so every candidate at that region
abstains. A missing table is treated as absent evidence rather than as evidence of cleanliness.
"""
from __future__ import annotations

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from classify_features_by_rank import CANON_TSV, GENUS_BOUNDARY  # noqa: E402

# Where the per-region collapse-group tables are deposited, and the regions they cover.
COLLAPSE_DIR = os.path.join(HERE, "refs")
COLLAPSE_REGIONS = ("V4", "V3-V4")

# The three tiers a candidate falls in, named for what each says about the attribution.
TIER_WITHIN = "within"        # a clean neighbourhood, at or above the genus boundary
TIER_BELOW = "below"          # a clean neighbourhood, below the genus boundary
TIER_ENTANGLED = "entangled"  # the neighbourhood pins no genus at this region


def neighbourhood_caller(roster_tsv=CANON_TSV, collapse_dir=COLLAPSE_DIR):
    """Return call(accession, region) -> (genus, is_clean) for a nearest described type strain.

    Built once and reused, because both tables are read in full and a per-candidate read would
    dominate the run.
    """
    with open(roster_tsv, newline="") as fh:
        acc2species = {r["accession"]: r["species_binomial"]
                       for r in csv.DictReader(fh, delimiter="\t") if r.get("species_binomial")}
    if not acc2species:
        raise ValueError(
            f"{roster_tsv} yielded no accession-to-species mapping, so every candidate would "
            f"abstain. That would be a property of this read rather than of the data.")

    group_genera = {}
    for region in COLLAPSE_REGIONS:
        path = os.path.join(collapse_dir, f"collapse_groups_{region}.tsv")
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} is missing. The abstention rule rests on it, and its absence would send a "
                f"whole region to the entangled tier without saying so.")
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                for member in r["members"].split(";"):
                    group_genera[(region, member.strip())] = int(r["n_genera"])

    def call(accession, region):
        species = acc2species.get(accession)
        if not species:
            return None, False
        genus = species.split()[0]
        if region not in COLLAPSE_REGIONS:
            return genus, False
        n_genera = group_genera.get((region, species))
        return genus, (n_genera is None or n_genera == 1)

    return call


def tier_of(identity, nearest_genus, clean):
    """Which attribution tier a candidate falls in.

    Takes the three values it uses rather than a positional record. The record this replaced grew a
    field, and every caller that unpacked it broke while every caller that indexed it did not.
    """
    if not (clean and nearest_genus):
        return TIER_ENTANGLED
    return TIER_WITHIN if identity >= GENUS_BOUNDARY else TIER_BELOW


def attributable(tiers):
    """The share of a group of candidates whose nearest relative pins one genus, as a percentage."""
    total = sum(tiers.values())
    if not total:
        return 0.0
    return 100.0 * (tiers.get(TIER_WITHIN, 0) + tiers.get(TIER_BELOW, 0)) / total
