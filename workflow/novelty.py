#!/usr/bin/env python
"""Novelty screen -- the conservative novel-candidate screen.

Runs Unassigner on the 460-record type-strain Lactobacillaceae reference and reads its
compatible set per query into a novelty call. The novel-candidate signal is Unassigner's own "not
assigned", an empty compatible set, from software "built to unassign, rather than assign" (Tanes
2024). No threshold and no model are added here. An empty set records that no described species
could be matched, which is weaker than evidence for a new one, so the call is "candidate". The
conservatism comes from Unassigner's beta-binomial and from the completeness of the reference: a
species the reference does not hold produces an empty set for the same reason a genuinely new one
does.

Calls per query:
  known_species    |compatible| == 1
  known_group      |compatible| >= 2 and the set matches a literature-named collapse group
                   (clusters.tsv) -> reported by that name
  ambiguous        |compatible| >= 2, unnamed set (16S genuinely cannot separate these species)
  novel_candidate  |compatible| == 0, no reference species compatible. The name is
                   downstream-stable rather than a claim: novel relative to this reference. This
                   screen makes no out_of_family call, because it runs Unassigner alone and
                   Unassigner carries no label above species. The recommended workflow decides
                   family membership at step 1 and reports an exclusion below 86.5%.
  no_family_hit    |compatible| == 0 and nothing aligned at >=90%, so either out-of-family or a
                   Lactobacillaceae divergent enough to fall below the 90% prefilter. Hedged:
                   absence of a >=90% hit is evidence of neither.

This is a screen rather than a species delimitation (Chun 2018 screen-then-confirm).
"""
import argparse
import collections
import csv
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classify import run_unassign, parse_output, compatible_sets, DEFAULT_REF

CLUSTERS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "clusters.tsv")

# 16S identity alone cannot decide family membership in the Lactobacillaceae. Measured by
# derive_family_bounds.py on full-length 16S, where the within-family and between-family
# distributions overlap almost completely.
#
#   within-family (105,570 type-strain pairs, vsearch iddef 1):
#       min 71.10%   P5 80.10%   median 87.70%   P95 93.30%
#   nearest sister families, up to (SILVA v138.2, order Lactobacillales, this family excluded):
#       Vagococcaceae 91.60 | Enterococcaceae 91.40 | Carnobacteriaceae 91.40
#       Catellicoccaceae 90.50 | Listeriaceae 89.80 | Aerococcaceae 89.40 | Streptococcaceae 88.60
#
# 84.4% of genuine within-family pairs are less similar to each other than the nearest sister
# sequence is to this family. A cut high enough to exclude the sisters (91.6%) discards 84.4% of the
# family. A cut low enough to keep them (71.1%) sits in Hackmann 2025's phylum band and admits
# everything. Yarza's 86.5% excludes about 45% of the family and admits all seven sister families.
# The family's own diversity (min 71.10%) falls below Hackmann's 5th percentile for families
# (80.1%), which is Zheng 2020's 25-genus split and Leuconostocaceae merge, measured. Hackmann 2025
# (IJSEM 75:006747) reports the same overlap pan-bacterially, and Edgar 2018 (PeerJ 6:e4652,
# doi:10.7717/peerj.4652) shows V4 identity cannot separate genus from family, order or class: at
# 95% identity on that region the probabilities that the lowest common rank is genus, family, order
# or class are each about 0.2. The rank probabilities also depend on how the reference is sampled,
# so a single number carries its reference with it -- P(LCR=family | V4, 97%) is 0.21 against
# BLAST16S and 0.60 against the ten-fold subsampled BLAST16S/10. All of this is full-length 16S,
# and a 253 nt read is worse.
#
# Consequence for this screen: it applies no out-of-family gate, because it runs Unassigner alone and
# Unassigner carries no label above species. A read matching no reference species is "not assignable
# to any known Lactobacillaceae species", and membership rests on the recruitment net (a crude 0.80
# identity recruit), which is a disclosure rather than a gate.
#
# This does not license removing the 86.5% boundary from the recommended workflow, where it means
# something else. There, step 1 decides family membership with dada2::assignTaxonomy against SILVA,
# and 86.5% (Yarza 2014) is applied below that verdict, separating a candidate undescribed
# genus-level unit from an exclusion. See FAMILY_BOUNDARY in classify_features_by_rank.py, which is
# the deposited rule. The measurement above is why the verdict is step 1's rather than a
# threshold's, and it is not an argument against the boundary in the role the workflow gives it.


def family_membership(query_fasta, reference, min_qcov=0.9):
    """Best gap-inclusive (iddef 1) identity per query over >=min_qcov of the query.
    Returns {query_id: best_pct_id}. It reports evidence and no verdict. No identity value separates
    the family from its sisters (see the header), so an in_family boolean would be a claim the
    measurement refutes.

    This is the identity over >=90% of the query, not a full-length projection. For a 250 bp V4
    read it is a 250 bp identity, which is why Yarza's >=1450 nt calibration does not transfer to
    it."""
    udb = os.path.splitext(reference)[0] + ".udb"
    db = udb if os.path.exists(udb) else reference
    with tempfile.NamedTemporaryFile("w+", suffix=".txt", delete=False) as tf:
        out = tf.name
    subprocess.run(
        ["vsearch", "--usearch_global", os.path.abspath(query_fasta), "--db", db,
         "--id", "0.50", "--iddef", "1", "--query_cov", str(min_qcov),
         "--maxaccepts", "0", "--maxrejects", "0", "--strand", "plus",
         "--userout", out, "--userfields", "query+id1"],
        check=True, stderr=subprocess.DEVNULL)
    best = {}
    with open(out) as f:
        for line in f:
            q, idv = line.rstrip("\n").split("\t")
            v = float(idv)
            if q not in best or v > best[q]:
                best[q] = v
    os.unlink(out)
    return best

NoveltyCall = collections.namedtuple(
    "NoveltyCall", ["query_id", "call", "detail", "n_compatible", "nearest_species", "nearest_prob"])


def load_clusters(fp=CLUSTERS_TSV):
    clusters = []
    with open(fp) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            clusters.append((row["cluster_name"],
                             frozenset(row["anchor_species"].split(";")),
                             row["region_scope"], row["source"]))
    return clusters


def match_clusters(compatible_names, clusters):
    """Named groups whose anchor species are all present in the compatible set and whose members do
    not extend into a genus outside the group (a cross-genus compatible set is not the named
    within-genus group -- MG-5). Region-scope enforcement needs the per-read region and is applied by
    the SRA-side map_calls.py, the canonical single-stage path."""
    s = set(compatible_names)
    genera = {n.split()[0] for n in compatible_names if n}
    out = []
    for name, anchors, _scope, _src in clusters:
        if anchors <= s and genera <= {a.split()[0] for a in anchors}:
            out.append(name)
    return out


def call_one(r, all_hits, clusters, fam):
    """r: CompatResult; all_hits: [(species, prob)] for every >=90% aligned species;
    fam: best identity over >=90% of the query, or None if nothing cleared that coverage."""
    names = [sp for sp, _ in r.compatible]
    if r.call == "assigned":
        return NoveltyCall(r.query_id, "known_species", names[0], 1, names[0], r.best[1])
    if r.call == "ambiguous":
        named = match_clusters(names, clusters)
        if named:
            # detail: group label(s) then the member species after ' :: ', so genus_layer derives
            # genus from the species (MG-1); matches map_calls.py's format exactly.
            return NoveltyCall(r.query_id, "known_group", "; ".join(named) + " :: " + "|".join(names),
                               r.n_compatible, r.best[0], r.best[1])
        return NoveltyCall(r.query_id, "ambiguous", "|".join(names),
                           r.n_compatible, r.best[0], r.best[1])
    # not_assigned -- empty compatible set. Split by the Yarza family gate (robust to the
    # E. coli-type spurious conserved-core >=90% hit that iddef-2 admits).
    best_id = fam
    nearest_sp, nearest_p = min(all_hits, key=lambda x: x[1]) if all_hits else ("", "")
    # One outcome, not two. Splitting novel_candidate from out_of_family would need a cut that
    # separates this family from its sisters on 16S alone, and the header records the measurement
    # showing none exists: 84.4% of genuine within-family pairs are less similar to each other than
    # the nearest sister family is to this one. 16S alone cannot tell a novel Lactobacillaceae from
    # a Vagococcus, so this screen declines to.
    #
    # The recommended workflow makes that split, and can, because step 1 has already decided family
    # membership from a classifier that carries ranks above species. This screen has no step 1.
    #
    # The evidence travels with the call either way: the best identity over >=90% of the query, and
    # the nearest species Unassigner was least able to rule out. Any bound can be applied to it
    # and its cost read off.
    idtxt = f"{best_id:.1f}%" if best_id is not None else "no >=90%-coverage hit"
    detail = f"no reference species compatible; best id over >=90% of query {idtxt}"
    if all_hits:
        detail += f"; nearest {nearest_sp} rule-out={nearest_p:.3g}"
    return NoveltyCall(r.query_id, "novel_candidate", detail, 0, nearest_sp, nearest_p)


def screen(query_fasta, output_dir, reference=DEFAULT_REF, threshold=None,
           soft=False, num_cpus=None, clusters=None, ref_mismatch_positions=None, jobs=1):
    if clusters is None:
        clusters = load_clusters()
    tsv = run_unassign(query_fasta, output_dir, reference, threshold, soft, num_cpus,
                       ref_mismatch_positions=ref_mismatch_positions, jobs=jobs)
    seen, by_query = parse_output(tsv)
    results = compatible_sets(seen, by_query)
    # family gate only needed for the not_assigned queries, but one vsearch pass over all
    # queries is cheap and keeps the code simple.
    fam = family_membership(query_fasta, reference)
    calls = []
    for r in results:
        calls.append(call_one(r, by_query.get(r.query_id, []), clusters, fam.get(r.query_id)))
    return calls


def write_calls(calls, out_fp):
    with open(out_fp, "w") as f:
        f.write("query_id\tcall\tdetail\tn_compatible\tnearest_species\tnearest_ruleout\n")
        for c in calls:
            f.write(f"{c.query_id}\t{c.call}\t{c.detail}\t{c.n_compatible}\t"
                    f"{c.nearest_species}\t{c.nearest_prob}\n")


def main():
    p = argparse.ArgumentParser(description="Conservative 16S novelty screen for Lactobacillaceae")
    p.add_argument("query_fasta")
    p.add_argument("--reference", default=DEFAULT_REF)
    p.add_argument("--output_dir", required=True)
    p.add_argument("--threshold", type=float, default=None,
                   help="Override unassign's own min_id default. Not passed unless given: the "
                        "tool's documented default (0.975 hard / 0.991 soft, Tanes 2024 p.5) is "
                        "the method. 0.9865 has no recorded origin.")
    p.add_argument("--soft_threshold", action="store_true")
    p.add_argument("--num_cpus", type=int)
    p.add_argument("--ref_mismatch_positions",
                   help="variable-rate DB (build_mismatch_db.py); omit for constant-rate")
    p.add_argument("--jobs", type=int, default=1,
                   help="split queries into N concurrent unassign processes (identical result, ~Nx faster)")
    p.add_argument("--calls", help="output TSV of per-query calls")
    args = p.parse_args()
    calls = screen(args.query_fasta, args.output_dir, args.reference,
                   args.threshold, args.soft_threshold, args.num_cpus,
                   ref_mismatch_positions=args.ref_mismatch_positions, jobs=args.jobs)
    if args.calls:
        write_calls(calls, args.calls)
    counts = collections.Counter(c.call for c in calls)
    print(f"queries: {len(calls)}  calls: {dict(counts)}", file=sys.stderr)
    for c in calls[:15]:
        print(f"{c.query_id}\t{c.call}\t{c.detail}")


if __name__ == "__main__":
    main()
