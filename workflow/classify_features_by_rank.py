"""Assign every in-family feature to the deepest rank its own evidence supports.

One rule, no per-genus special cases. Stage 2 already answers the question "which named species can
this read not be?"; reading the size of that compatible set answers "how deep can this read be
placed?" directly. An empty set means every named species was excluded, which is a novelty assertion
by design, and the distance to the nearest type strain then decides whether the novelty is within
this family and at which rank.

    compatible set          identity to nearest type strain   outcome
    exactly 1 species       -                                 species named
    >1 species, 1 genus     -                                 genus named, species abstained
    >1 genus                -                                 family only, genus abstained
    empty                   >= 98.65 %                        not novel; rule-out overshoot
    empty                   94.5 - 98.65 %                    novel species
    empty                   86.5 - 94.5 %                     novel genus
    empty                   < 86.5 %, or no alignable hit     not this family
    empty, artefact fate    -                                 removed by the artefact cascade
    any, called chimeric    -                                 removed by the artefact cascade

The chimera screen applies to every in-family feature, because a chimera of two described species
can be compatible with one of them, or with a set. The other artefact filters apply to the empty
set alone.

The rule is region-adaptive by construction: a region carrying more sequence information rules more
species out, so its sets are smaller and it reports deeper. No region is held to another's limit, and
nothing is imputed to fill a rank the evidence does not reach.

Genus comes from the compatible set rather than from stage 1's `genus_call`, so a genus SILVA
cannot name appears wherever its set is genus-pure, and no list of special cases is maintained.
Stage 1 holds exactly one job here, the family gate that admits a feature to stage 2.

Abstention is an output. `family` is a real detection of the family at a site and is retained for
family-level reporting; it is excluded from every genus and species table, because the evidence does
not name a genus.
"""
import argparse
import collections
import csv
import hashlib
import os
import re
import sys

import paths

# Rank boundaries on 16S identity. Each states its source below, so a cited value stays
# distinguishable from a placeholder.
#
#   98.65  species boundary, gaps excluded. Kim, Oh, Park & Chun 2014, IJSEM 64:346-351,
#          doi:10.1099/ijs.0.059774-0. The source is not Yarza, which defines no such boundary.
#   94.5   genus boundary.  Yarza et al. 2014, Nat Rev Microbiol 12:635-645, doi:10.1038/nrmicro3330
#   86.5   family boundary. Yarza et al. 2014, same table as the genus boundary. Its one definition
#          is src/version.py, read through paths.py, which the database build reads as well.
#
# All three are derived from full-length 16S and are applied here to fragments. The per-region
# outcome profile is emitted alongside, so each region's behaviour under the same rule is visible
# rather than pooled into one number.
#
# FAMILY_BOUNDARY does not decide family membership. Step 1 owns it, and a query that leaves
# the Lactobacillaceae lineage at any assigned rank leaves the workflow there. 16S identity alone
# cannot decide family membership in this family, because derive_family_bounds.py measures the
# within-family and sister-family distributions overlapping almost completely, which is why the
# verdict is step 1's and not a threshold's. FAMILY_BOUNDARY is applied only below that verdict, to a
# query with an empty compatible set, as the boundary between a candidate undescribed genus-level
# unit and an exclusion. It is the same 86.5% the build applies to quarantine a contaminated genome per copy.
SPECIES_BOUNDARY = 98.65
GENUS_BOUNDARY = 94.5
FAMILY_BOUNDARY = paths.FAMILY_BOUNDARY

# The stage-3 fate that reached clustering without being withdrawn by any artefact filter.
SURVIVED_ARTEFACT_CASCADE = "candidate_clustered"

# The fate that names a described species rather than an artefact. Filter g screens a novelty
# candidate against LactoTypeDB's per-region inserts for the described species the reference carries
# no full-length type-strain 16S for. A match is reference incompleteness, so folding it into
# `removed_artefact` withdraws a confident match to a named species from the family counts as well as
# from novelty. The open-reference convention retains, clusters and reports the reads that fail a
# reference (Rideout et al. 2014, PeerJ 2:e545).
#
# It resolves by the same rule as every other feature, the cardinality of the compatible species set,
# so no new outcome value is coined. The `evidence` column records which reference the answer came
# from, so a species-level claim can be filtered or footnoted.
FALLBACK_RESCUED = "removed_unrepresented_species"

# A row's rank call is measured against the deposited 460 full-length type
# strains. The fallback is a primer-flanked regional insert from a sequence that failed the
# reference's own admission gates, which is weaker evidence for the same conclusion, so the two stay
# distinguishable in the deposited table. Stage 3 searches an abstaining type strain with no fallback
# insert at a region through the inserts it cuts from the strain's rrn copies, and a name matched
# that way carries a value of its own.
EVIDENCE_REFERENCE = "type_strain_reference"
EVIDENCE_FALLBACK = "region_fallback_insert"
EVIDENCE_RRN_COPY = "region_rrn_copy_insert"
# The source field stage 3 writes into the header of an insert cut from an rrn copy.
RRN_COPY_SOURCE = "multicopy_rrn"


def evidence_for(from_reference, names, via_rrn_copy):
    """The evidence value of a row, joined by '+': type_strain_reference where stage 2's set is not
    empty, region_fallback_insert where one of `names` matched a fallback insert, and
    region_rrn_copy_insert where one of them matched an insert cut from an rrn copy."""
    parts = [EVIDENCE_REFERENCE] if from_reference else []
    if set(names) - via_rrn_copy:
        parts.append(EVIDENCE_FALLBACK)
    if set(names) & via_rrn_copy:
        parts.append(EVIDENCE_RRN_COPY)
    return "+".join(parts)

# Ordered so the emitted tables and the printed profile agree, and so the ranks read in order.
OUTCOMES = ("species", "genus", "family",
            "undescribed_species", "undescribed_genus",
            "excluded_overshoot", "excluded_not_family", "removed_artefact")

# The display name of each outcome. Held here, beside the rule that assigns them, so a table
# and a figure cannot label one outcome two ways. The two undescribed classes share a label because
# rank is not decidable from one amplicon region and the two do not partition.
OUTCOME_LABEL = {
    "species": "named to species",
    "genus": "named to genus",
    "family": "ambiguous: in-family, genus not resolvable",
    "undescribed_species": "candidate undescribed",
    "undescribed_genus": "candidate undescribed",
    "removed_artefact": "removed as an artefact",
    "excluded_not_family": "excluded: below the family boundary",
    "excluded_overshoot": "excluded: rule-out overshoot",
}


def outcome_label(code):
    """The display name for an outcome code, or the code where none is declared."""
    return OUTCOME_LABEL.get(code, code)


# The two candidate undescribed outcomes, read by the worked example's analysis scripts, so the
# set has one definition.
UNDESCRIBED = frozenset({"undescribed_species", "undescribed_genus"})


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def repo_root(start=__file__):
    """The repository root, found from this file by marker. Mirrors pipeline/repo_root.sh.

    By marker, not by counting parents. This file is read from two locations at different depths,
    the working tree and the deposited copy, so a fixed number of `..` is right in one and silently
    wrong in the other.
    """
    d = os.path.dirname(os.path.abspath(start))
    while not os.path.isfile(os.path.join(d, "src", "version.py")):
        parent = os.path.dirname(d)
        if parent == d:
            sys.exit(f"FATAL: cannot find the repository root above {start}. Expected an ancestor "
                     f"holding src/version.py.")
        d = parent
    return d


# The reference's own canonical roster, resolved from this repository. Stage 2 returns the label
# carried in the reference FASTA header, which is the name the record was deposited under, and three
# of those names sit in a genus the taxon no longer belongs to. Reading the genus from such a label
# splits a genus-pure set across two genus tokens, so the feature abstains at family rank on a
# nomenclatural artefact rather than on its evidence. The reference project already resolves this
# once, keyed on ACCESSION, and that resolution is imported here rather than re-implemented. A
# hand-rolled copy diverges from it, and the label-keyed map it also publishes is lossy for exactly
# the two names that matter, because a name is not a key.
_REPO = repo_root()
CANON_REF = os.path.join(_REPO, "outputs", "classifier", "db", "unassigner_species.fasta")
CANON_TSV = os.path.join(_REPO, "outputs", "classifier", "canonical_species.tsv")
_SUBSP = re.compile(r"\s+subsp\..*$")


def load_canonical_roster(ref_fasta, canon_tsv):
    """The label stage 2 emits -> the canonical species binomial, via the record's accession.

    Stage 2 emits the header label with any subspecies epithet already collapsed, so the key built
    here applies the same collapse before joining. Two emitted labels may share one canonical, which
    is the point: deduplicating the mapped set is what returns a genus-pure feature to genus rank.
    """
    acc_to_canon = {}
    with open(canon_tsv, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc_to_canon[row["accession"]] = row["species_binomial"]
    emitted_to_canon, renamed = {}, {}
    with open(ref_fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            parts = line[1:].rstrip("\n").split("\t", 1)
            if len(parts) != 2:
                sys.exit(f"FAIL: reference header is not `accession<TAB>species`: {line[:80]!r}")
            acc, label = parts[0], parts[1].strip()
            if acc not in acc_to_canon:
                sys.exit(f"FAIL: reference accession {acc} is absent from {canon_tsv}. The roster "
                         "would silently omit it, so the two files are not one build.")
            canon, emitted = acc_to_canon[acc], _SUBSP.sub("", label)
            if emitted_to_canon.get(emitted, canon) != canon:
                sys.exit(f"FAIL: emitted label {emitted!r} resolves to two canonical species, "
                         f"{emitted_to_canon[emitted]!r} and {canon!r}; the map is not single-valued")
            emitted_to_canon[emitted] = canon
            if emitted.split(" ")[0] != canon.split(" ")[0]:
                renamed[emitted] = canon
    return emitted_to_canon, renamed


def load_in_family(stage1_path):
    """The features stage 1 admitted to the family. Stage 1 has no other job in this rule."""
    in_family = set()
    verdicts = collections.Counter()
    with open(stage1_path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            verdicts[row["verdict"]] += 1
            if row["verdict"] == "in_family":
                in_family.add(row["feature"])
    if not in_family:
        sys.exit(f"FAIL: {stage1_path} yielded zero in_family features")
    return in_family, verdicts


def load_artefact_fates(stage3_path):
    """feature -> (fate, identity or None) for every feature stage 2 ruled out of all references.

    A blank identity means vsearch returned no alignable hit at any identity, which is not the same
    quantity as a low identity and must not be coerced to one. It is carried as
    None and lands in the same outcome as a hit below the family boundary, but the two are counted
    separately in the provenance sidecar so the split stays visible.
    """
    fate_of, identity_of = {}, {}
    no_hit = 0
    reader = csv.DictReader(open(stage3_path, newline=""), delimiter="\t")
    # A table with its header and no data rows is the artefact stage 3 writes when stage 2 leaves
    # no not_assigned feature, which is a run where every feature was placed or was ambiguous. That
    # is a result, so it is distinguished here from a truncated or headerless file by requiring the
    # declared columns to be present. A feature that needs a fate and has none is caught per
    # feature in classify(), where the join can be named.
    if reader.fieldnames is None or "feature" not in reader.fieldnames:
        sys.exit(f"FAIL: {stage3_path} carries no header. Expected the columns stage 3 declares, "
                 f"found {reader.fieldnames!r}.")
    for row in reader:
        feat = row["feature"]
        fate_of[feat] = row["fate"]
        raw = (row["identity_to_type_strains"] or "").strip()
        if raw:
            try:
                identity_of[feat] = float(raw)
            except ValueError:
                sys.exit(f"FAIL: {stage3_path} carries a non-numeric identity {raw!r} on {feat}; a "
                         "value that fails its own format is a bug, not a row to skip")
        else:
            identity_of[feat] = None
            no_hit += 1
    return fate_of, identity_of, no_hit


def load_fallback_matches(path, source=None):
    """feature -> {described species} it matched in a stage 3 fallback match table, or, given
    `source`, the species of its matches to a target of that source. filter_g.matched.tsv holds the
    empty sets filter g withdrew to a reference-absent species, and fallback_all.matched.tsv every
    in-family query.

    The header's first '|'-delimited field is the species, by the fallback reference's own documented
    contract, and the second the source of the sequence. Names arrive underscore-joined and are
    normalised to the binomial spelling used everywhere else.
    """
    out = collections.defaultdict(set)
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0]:
                head = p[1].split("|")
                if source is None or head[1:2] == [source]:
                    out[p[0].split(";")[0]].add(head[0].replace("_", " ").strip())
    return out


# The artefact class of each stage-3 fate that withdraws a feature, carried per row so the single
# `removed_artefact` outcome stays separable by cause in the deposited table.
ARTEFACT_CLASS = {
    "removed_chimera": "chimera",
    "removed_multicopy_rrn": "multicopy_rrn",
    "removed_conspecific": "conspecific",
}


def load_chimera_calls(path, in_family):
    """feature -> (samples_present, samples_chimeric, samples_borderline, call), required for every
    in-family feature."""
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["call"] not in ("chimeric", "not_chimeric"):
                sys.exit(f"FAIL: {path} carries an unrecognised call {row['call']!r}")
            out[row["feature"]] = (int(row["samples_present"]), int(row["samples_chimeric"]),
                                   int(row["samples_borderline"]), row["call"])
    missing = in_family - set(out)
    if missing:
        sys.exit(f"FAIL: {len(missing)} in-family features carry no chimera call, e.g. "
                 f"{sorted(missing)[:3]}. The call table and stage 1 are not from one query set.")
    return out


def load_fallback_screen(path):
    """feature -> (fallback_screen, {matched names}, abstaining_untested_at_region), for every
    in-family query, from stage 3's fallback_screen_all.tsv. abstaining_untested_at_region names the
    type strains for which the release holds no sequence that yields the query's region insert: the
    abstaining type strains with no fallback insert there and no rrn copy that yields one, and the
    type strains whose record begins or ends inside the region's insert. Stage 3 writes the table on
    every run, including a run without fallback inserts, so an absent table is a stage 3 from another
    build."""
    out = {}
    if not os.path.exists(path):
        sys.exit(f"FAIL: {path} does not exist. Stage 3 writes it on every run, so the stage-3 "
                 "directory is from another build of the workflow.")
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            names = {n.strip() for n in row["fallback_names"].split(";") if n.strip()}
            out[row["feature"]] = (row["fallback_screen"], names,
                                   row["abstaining_untested_at_region"])
    return out


def classify(stage2_path, in_family, fate_of, identity_of, canon, fallback, chimera=None,
             fb_screen=None, via_rrn_copy=None):
    """One row per in-family feature. Outcomes are mutually exclusive and exhaustive over in_family."""
    fb_screen = fb_screen or {}
    via_rrn_copy = via_rrn_copy or {}
    rows = []
    seen = set()
    unmapped = collections.Counter()
    for row in csv.DictReader(open(stage2_path, newline=""), delimiter="\t"):
        feat = row["query_id"]
        if feat not in in_family:
            sys.exit(f"FAIL: {feat} is in the stage-2 table but not in stage 1's in_family set. "
                     "Stage 1 gates stage 2, so this cannot happen and the two tables are not from "
                     "one run.")
        seen.add(feat)
        raw = [s.strip() for s in (row["compatible_species"] or "").split("|") if s.strip()]
        for s in raw:
            if s not in canon:
                unmapped[s] += 1
        # Cardinality is counted on the canonical species, never on the reference's record labels:
        # the question is how many species survive rule-out, and scoring it at the granularity the
        # reference happens to carry answers a stricter question.
        compatible = sorted({canon.get(s, s) for s in raw})
        genera = sorted({s.split(" ")[0] for s in compatible})
        identity = identity_of.get(feat)
        evidence = EVIDENCE_REFERENCE
        artefact = ""
        screen, fb_names, untested = fb_screen.get(feat, ("not_recorded", set(), ""))

        # A non-empty set that also matches the insert of a name the reference cannot represent
        # carries that name, because the reference's rule-out never tested it. The set is then
        # counted by the same cardinality rule.
        if raw and fb_names - set(compatible):
            evidence = evidence_for(True, fb_names - set(compatible), via_rrn_copy.get(feat, set()))
            compatible = sorted(set(compatible) | fb_names)
            genera = sorted({s.split(" ")[0] for s in compatible})
        if len(compatible) == 1:
            outcome, genus, species = "species", genera[0], compatible[0]
        elif len(compatible) > 1 and len(genera) == 1:
            outcome, genus, species = "genus", genera[0], ""
        elif len(compatible) > 1:
            outcome, genus, species = "family", "", ""
        else:
            genus = species = ""
            fate = fate_of.get(feat)
            if fate is None:
                sys.exit(f"FAIL: {feat} has an empty compatible set but no stage-3 fate. Every "
                         "ruled-out feature enters stage 3, so a missing fate is a broken join, "
                         "not an absent result.")
            if fate == FALLBACK_RESCUED:
                # A described species the reference could not represent at this feature's own region.
                # Same cardinality rule as above, on the fallback's compatible set.
                fb = sorted(fallback.get(feat, ()))
                if not fb:
                    sys.exit(f"FAIL: {feat} carries the {FALLBACK_RESCUED!r} fate but no row in the "
                             "filter-g match table. The fate says a described species was matched and "
                             "the evidence for which one is missing, so the feature cannot be placed. "
                             "Pass --filter-g pointing at the stage-3 run that produced this fate.")
                fgen = sorted({s.split(" ")[0] for s in fb})
                evidence = evidence_for(False, fb, via_rrn_copy.get(feat, set()))
                compatible, genera = fb, fgen
                if len(fb) == 1:
                    outcome, genus, species = "species", fgen[0], fb[0]
                elif len(fgen) == 1:
                    outcome, genus, species = "genus", fgen[0], ""
                else:
                    outcome, genus, species = "family", "", ""
            elif fate != SURVIVED_ARTEFACT_CASCADE:
                outcome = "removed_artefact"
                artefact = ARTEFACT_CLASS.get(fate, fate)
            elif identity is None or identity < FAMILY_BOUNDARY:
                # A divergence backstop against a stage-1 false admission, rather than a rank
                # determination. Stage 1 owns the family verdict and is validated by hold-out. This
                # line stops a sibling-family sequence being reported as an undescribed
                # Lactobacillaceae.
                #
                # The full-length value is applied to a fragment, which is safe in the one direction
                # that matters here. For distant pairs only the conserved stretches align, so a
                # fragment reports higher identity than the whole gene, and a feature measured below
                # this boundary on a fragment is below it at full length too. A fragment can fail to
                # push an impostor below the boundary and cannot push a true family member below it,
                # so the boundary is permissive.
                outcome = "excluded_not_family"
            elif identity >= SPECIES_BOUNDARY:
                outcome = "excluded_overshoot"
            elif identity >= GENUS_BOUNDARY:
                outcome = "undescribed_species"
            else:
                outcome = "undescribed_genus"

        if chimera is None:
            present = flagged = border = "not_applied"
            # A stage-3 chimera withdrawal comes from a call table. Without that table here, the
            # non-empty sets it calls chimeric would stay reported and every row would read
            # not_applied, so the run stops.
            if fate_of.get(feat) == "removed_chimera":
                sys.exit(f"FAIL: {feat} has stage-3 fate 'removed_chimera' and step 4 was given no "
                         f"--chimera-calls; pass it the call table stage 3 read")
        else:
            present, flagged, border, ccall = chimera[feat]
            # Stage 3 withdraws an empty set as chimeric from the same calls. The two must agree.
            if (fate_of.get(feat) == "removed_chimera") != (not raw and ccall == "chimeric"):
                sys.exit(f"FAIL: {feat} has stage-3 fate {fate_of.get(feat)!r} and chimera call "
                         f"{ccall!r}; stage 3 and the call table are not from one run")
            if ccall == "chimeric" and outcome != "removed_artefact":
                outcome, genus, species, artefact = "removed_artefact", "", "", "chimera"

        # The raw record count is carried beside the canonical one so the collapse stays observable
        # and invertible in the deposited table.
        rows.append((feat, outcome, genus, species, len(compatible), len(genera),
                     "" if identity is None else f"{identity:.1f}", len(raw), evidence,
                     artefact, present, flagged, border, screen, untested))

    if unmapped:
        sys.exit(f"FAIL: {len(unmapped)} distinct compatible-set labels are absent from the "
                 f"canonical roster, e.g. {sorted(unmapped)[:3]}. A label the roster does not hold "
                 "means stage 2 ran against a different reference build, and mapping only the "
                 "majority would discard the rest without a word.")
    missing = in_family - seen
    if missing:
        sys.exit(f"FAIL: {len(missing)} in-family features have no stage-2 row "
                 f"({sorted(missing)[:3]}). The rule would score a partial universe.")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage1", required=True, help="stage1_all.tsv (the family gate)")
    ap.add_argument("--stage2", required=True, help="stage2_summary.tsv (the compatible set)")
    ap.add_argument("--stage3", required=True, help="stage3_fate.tsv (artefact fate + identity)")
    ap.add_argument("--filter-g", default=None,
                    help="filter_g.matched.tsv from the SAME stage-3 run; defaults to the sibling of "
                         "--stage3. Required whenever that run applied filter g.")
    ap.add_argument("--feat-region", default=None,
                    help="feat_region.tsv; emits the per-region outcome profile if given")
    ap.add_argument("--reference", default=CANON_REF,
                    help="the stage-2 reference FASTA, read for its accession-to-label header map")
    ap.add_argument("--canonical-species", default=CANON_TSV,
                    help="accession -> canonical species binomial, from the reference project")
    ap.add_argument("--chimera-calls", default=None,
                    help="chimera_calls.tsv from pipeline/chimera_screen.py over the same query set; "
                         "without it the chimera screen is recorded as not applied on every row")
    ap.add_argument("--out", required=True, help="output directory; must not already exist")
    a = ap.parse_args()
    if os.path.exists(a.out):
        sys.exit(f"REFUSING: {a.out} exists. These builds are never overwritten in place.")
    # Stage 3 removes an earlier run's outputs when it starts and writes this record on every exit
    # that completes, so a missing record means stage 3 did not complete in this folder, and any
    # stage 3 table beside it belongs to no finished run.
    s3_prov = os.path.join(os.path.dirname(os.path.abspath(a.stage3)), "stage3.provenance.tsv")
    if not os.path.exists(s3_prov):
        sys.exit(f"FAIL: {s3_prov} is absent. Stage 3 writes it on every run that completes, so stage 3 "
                 f"stopped in this folder or was not run there; re-run stage 3 before step 4")

    canon, renamed = load_canonical_roster(a.reference, a.canonical_species)
    print(f"canonical roster: {len(canon)} emitted labels -> {len(set(canon.values()))} species; "
          f"{len(renamed)} carry a genus the taxon has left")
    for old in sorted(renamed):
        print(f"  {old} -> {renamed[old]}")
    in_family, verdicts = load_in_family(a.stage1)
    fate_of, identity_of, no_hit = load_artefact_fates(a.stage3)

    # The filter-g evidence comes from the same stage-3 run as the fates, or a feature would be
    # placed against a match table that describes a different search. Defaulted to the
    # sibling for that reason, and required whenever the fate table says filter g ran.
    fg_path = a.filter_g or os.path.join(os.path.dirname(os.path.abspath(a.stage3)),
                                         "filter_g.matched.tsv")
    n_rescued = sum(1 for v in fate_of.values() if v == FALLBACK_RESCUED)
    if n_rescued and not os.path.exists(fg_path):
        sys.exit(f"FAIL: {n_rescued} feature(s) carry the {FALLBACK_RESCUED!r} fate but "
                 f"{fg_path} does not exist. Those features matched a described species and the "
                 f"record of which one is missing; treating them as artefacts would discard a "
                 f"confident match to a named species.")
    fallback = load_fallback_matches(fg_path)
    print(f"filter-g rescue: {n_rescued} feature(s) withdrawn to a described species the reference "
          f"cannot represent; {len(fallback)} carry a match row")

    chimera = load_chimera_calls(a.chimera_calls, in_family) if a.chimera_calls else None
    # Stage 3 records whether filter a read a call table. Where it did, this step reads one too, or
    # the non-empty sets the table calls chimeric would be reported as named calls.
    with open(s3_prov, newline="") as fh:
        prov = dict(line.rstrip("\n").split("\t", 1) for line in fh if "\t" in line)
    if chimera is None and prov.get("filter_a_chimera") == "applied":
        sys.exit(f"FAIL: {s3_prov} records filter a as applied, from "
                 f"{prov.get('filter_a_chimera_calls', 'an unrecorded table')}, and step 4 was "
                 f"given no --chimera-calls; pass it the same call table")
    fb_screen = load_fallback_screen(os.path.join(os.path.dirname(os.path.abspath(a.stage3)),
                                                  "fallback_screen_all.tsv"))
    missing_fb = in_family - set(fb_screen)
    if missing_fb:
        sys.exit(f"FAIL: {len(missing_fb)} in-family features have no fallback screen row, e.g. "
                 f"{sorted(missing_fb)[:3]}. The screen and stage 1 are not from one query set.")
    # The fallback matches of every in-family query, whose target headers name the source of each
    # matched sequence, so a name matched through an insert cut from an rrn copy is marked as such.
    fa_path = os.path.join(os.path.dirname(os.path.abspath(a.stage3)), "fallback_all.matched.tsv")
    if not os.path.exists(fa_path):
        sys.exit(f"FAIL: {fa_path} does not exist. Stage 3 writes it on every run, so the stage-3 "
                 "directory is from another build of the workflow.")
    via_rrn_copy = load_fallback_matches(fa_path, RRN_COPY_SOURCE)
    rows = classify(a.stage2, in_family, fate_of, identity_of, canon, fallback, chimera, fb_screen,
                    via_rrn_copy)

    counts = collections.Counter(r[1] for r in rows)
    unknown = set(counts) - set(OUTCOMES)
    if unknown:
        sys.exit(f"FAIL: undeclared outcome(s) {sorted(unknown)}")
    if sum(counts.values()) != len(in_family):
        sys.exit(f"FAIL: outcomes sum to {sum(counts.values())}, in_family is {len(in_family)}")

    os.makedirs(a.out)
    with open(os.path.join(a.out, "feature_rank_calls.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "outcome", "genus", "species", "n_compatible_species",
                    "n_compatible_genera", "identity_to_type_strains",
                    "n_compatible_records_raw", "evidence", "artefact_class",
                    "chimera_samples_present", "chimera_samples_called",
                    "chimera_samples_borderline", "fallback_screen",
                    "abstaining_untested_at_region"])
        w.writerows(sorted(rows))

    with open(os.path.join(a.out, "rank_outcome_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["outcome", "n_features", "pct_of_in_family"])
        for o in OUTCOMES:
            w.writerow([o, counts[o], f"{100.0 * counts[o] / len(in_family):.2f}"])

    region_of = {}
    if a.feat_region:
        reader = csv.DictReader(open(a.feat_region, newline=""), delimiter="\t")
        # The census names its key `feat_id` while every pipeline table names it `feature`. Reading
        # the wrong one yields an empty join, which reads downstream as "no region measured" rather
        # than as a join that never joined, so the column is resolved
        # explicitly and a shape this reader does not recognise stops the build.
        key = next((c for c in ("feat_id", "feature") if c in (reader.fieldnames or [])), None)
        if key is None:
            sys.exit(f"FAIL: {a.feat_region} carries neither `feat_id` nor `feature`; header is "
                     f"{reader.fieldnames}")
        for row in reader:
            region_of[row[key]] = row["region"]
        overlap = len(region_of.keys() & in_family)
        if overlap == 0:
            sys.exit(f"FAIL: the region table and the in-family set share zero keys, so the two "
                     f"sides are in different key spaces. Region rows {len(region_of)}, in_family "
                     f"{len(in_family)}, sample region key {sorted(region_of)[:1]}, sample family "
                     f"key {sorted(in_family)[:1]}")
        print(f"region join: {overlap} of {len(in_family)} in-family features carry a region row")
        profile = collections.defaultdict(collections.Counter)
        for feat, outcome in ((r[0], r[1]) for r in rows):
            profile[region_of.get(feat, "no_region_record")][outcome] += 1
        with open(os.path.join(a.out, "rank_outcome_by_region.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["region", "n_features"] + [f"pct_{o}" for o in OUTCOMES]
                       + [f"n_{o}" for o in OUTCOMES])
            for region in sorted(profile):
                c = profile[region]
                n = sum(c.values())
                w.writerow([region, n] + [f"{100.0 * c[o] / n:.1f}" for o in OUTCOMES]
                           + [c[o] for o in OUTCOMES])

    with open(os.path.join(a.out, "rank_calls.provenance.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "value"])
        w.writerow(["rule", "stage-2 compatible-set cardinality; distance bands for the empty set"])
        w.writerow(["species_boundary_pct", SPECIES_BOUNDARY])
        w.writerow(["species_boundary_origin", "Kim et al. 2014 IJSEM, doi:10.1099/ijs.0.059774-0"])
        w.writerow(["genus_boundary_pct", GENUS_BOUNDARY])
        w.writerow(["genus_boundary_origin", "Yarza et al. 2014 Nat Rev Microbiol, doi:10.1038/nrmicro3330"])
        w.writerow(["family_boundary_pct", FAMILY_BOUNDARY])
        w.writerow(["family_boundary_origin", "Yarza et al. 2014, same table as the genus boundary"])
        w.writerow(["boundaries_derived_from", "full-length 16S; applied to fragments (stated limitation)"])
        w.writerow(["set_cardinality_rank", "species; the reference's record labels are resolved to "
                    "canonical species before counting"])
        w.writerow(["canonical_roster_emitted_labels", len(canon)])
        w.writerow(["canonical_roster_species", len(set(canon.values()))])
        w.writerow(["canonical_roster_genus_renames", "; ".join(f"{k} -> {renamed[k]}"
                                                                for k in sorted(renamed))])
        for key, path in (("stage1", a.stage1), ("stage2", a.stage2), ("stage3", a.stage3),
                          ("reference", a.reference), ("canonical_species", a.canonical_species)):
            w.writerow([f"input_{key}", os.path.abspath(path)])
            w.writerow([f"sha256_{key}", sha256(path)])
        if a.feat_region:
            w.writerow(["input_feat_region", os.path.abspath(a.feat_region)])
            w.writerow(["sha256_feat_region", sha256(a.feat_region)])
        w.writerow(["script", os.path.abspath(__file__)])
        w.writerow(["sha256_script", sha256(__file__)])
        for verdict in sorted(verdicts):
            w.writerow([f"stage1_verdict_{verdict}", verdicts[verdict]])
        w.writerow(["stage3_rows", len(fate_of)])
        w.writerow(["stage3_no_alignable_hit", no_hit])
        # `input_<name>` / `sha256_<name>`, the convention every other input follows and the one the
        # state check resolves against. A sha256 row whose input row is named differently reads as an
        # input that cannot be resolved, so the filter-g match table is hash-pinned on the same
        # convention as every other input to this build.
        if os.path.exists(fg_path):
            w.writerow(["input_filter_g", os.path.abspath(fg_path)])
            w.writerow(["sha256_filter_g", sha256(fg_path)])
        else:
            w.writerow(["input_filter_g", "absent"])
        w.writerow(["input_fallback_all", os.path.abspath(fa_path)])
        w.writerow(["sha256_fallback_all", sha256(fa_path)])
        w.writerow(["filter_g_features_rescued", n_rescued])
        w.writerow(["filter_g_rule", "a described species the reference cannot represent at the "
                                     "feature's own region is placed by the SAME compatible-set "
                                     "cardinality rule as every other feature, and marked "
                                     f"evidence={EVIDENCE_FALLBACK}, or evidence={EVIDENCE_RRN_COPY} "
                                     "where it matched an insert cut from an rrn copy"])
        for ev, n in sorted(collections.Counter(r[8] for r in rows).items()):
            w.writerow([f"evidence_{ev}", n])
        if a.chimera_calls:
            w.writerow(["input_chimera_calls", os.path.abspath(a.chimera_calls)])
            w.writerow(["sha256_chimera_calls", sha256(a.chimera_calls)])
        else:
            w.writerow(["input_chimera_calls", "not_applied"])
        for ac, n in sorted(collections.Counter(r[9] for r in rows if r[9]).items()):
            w.writerow([f"artefact_class_{ac}", n])
        for fs, n in sorted(collections.Counter(r[13] for r in rows).items()):
            w.writerow([f"fallback_screen_{fs}", n])
        role = ("a divergence backstop against a stage-1 false admission, not a rank determination; "
                "stage 1 owns the family verdict")
        w.writerow(["family_boundary_role", role])
        w.writerow(["in_family_features", len(in_family)])
        for o in OUTCOMES:
            w.writerow([f"outcome_{o}", counts[o]])

    print(f"in_family {len(in_family)}\n")
    for o in OUTCOMES:
        print(f"  {o:>22s}  {counts[o]:>8d}  {100.0 * counts[o] / len(in_family):>6.2f} %")
    print(f"\n-> {a.out}")


if __name__ == "__main__":
    main()
