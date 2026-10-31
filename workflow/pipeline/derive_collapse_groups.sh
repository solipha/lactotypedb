#!/usr/bin/env bash
# Derive collapse groups from measurement, for the configuration stage 2 actually runs.
#
# A collapse group is a set of species that this amplicon cannot separate: query a type strain and the
# rule-out returns not only its own species but its neighbours, in both directions. Reporting a single
# name for a query inside such a group would assert a resolution the region does not carry.
#
# The previous group list was assembled from four literature reports. That is a fine cross-check but it
# is not a measurement made here, it covers only the taxa somebody happened to publish on, and it
# cannot be region-specific. This derives the groups directly. Each of the 460 type
# strains is queried against the 460 reference at a given region, under the stage-2 settings (hard
# min_id 0.975, constant rate), and groups are the connected components of the "survives in the other's
# compatible set" graph.
#
# Edges are made SYMMETRIC before components are taken. Rule-out is not guaranteed reciprocal -- A may
# survive B's test while B fails A's -- and treating a one-way edge as a link would merge groups that
# are not mutually inseparable. Both the symmetric (default, conservative) and the one-way counts are
# reported so the choice is visible rather than buried.
#
# Usage:
#   derive_collapse_groups.sh --region V4 [--outdir <dir>] [--jobs 8]
set -euo pipefail

REGION="V4"; JOBS=8
WS="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck disable=SC1091
source "$WS/pipeline/repo_root.sh"
REPO="$(ltdb_repo_root "$WS")" || exit 1
OUTDIR="$WS/refs"
# Resolved from this repository rather than from a literal home directory (see repo_root.sh).
REGDIR="$(ltdb_release_dir "$REPO")/regions/reference"
REFERENCE="$REPO/outputs/classifier/db/unassigner_species.fasta"
ENVNAME="ltdb_classifier"

while [ $# -gt 0 ]; do
  case "$1" in
    --region) REGION=$2; shift 2 ;;
    --outdir) OUTDIR=$2; shift 2 ;;
    --jobs)   JOBS=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

QUERY="$REGDIR/$REGION.fasta"
[ -s "$QUERY" ] || { echo "FATAL: no region extraction at $QUERY" >&2; exit 1; }
ENVBIN="$(ltdb_env_bin "$ENVNAME")" && [ -x "$ENVBIN/python" ] || {
  echo "FATAL: no conda environment $ENVNAME with a python under $(ltdb_conda_roots | tr '\n' ' ')" >&2; exit 1; }
mkdir -p "$OUTDIR" "$OUTDIR/_work_$REGION"

echo "  region $REGION: $(grep -c '^>' "$QUERY") queries against $(grep -c '^>' "$REFERENCE") references"

# Stage-2 settings exactly: no --soft_threshold (hard 0.975), no --ref_mismatch_positions (constant).
PATH="$ENVBIN:$PATH" "$ENVBIN/python" "$WS/classify.py" \
    "$QUERY" --reference "$REFERENCE" \
    --output_dir "$OUTDIR/_work_$REGION/un" --jobs "$JOBS" \
    --summary "$OUTDIR/_work_$REGION/summary.tsv"

"$ENVBIN/python" - "$OUTDIR/_work_$REGION/summary.tsv" "$REFERENCE" "$OUTDIR/collapse_groups_$REGION.tsv" "$REGION" <<'PY'
import csv, sys, collections
summary, reference, out_fp, region = sys.argv[1:5]

# Fold subspecies to species before anything else. Unassigner names species binomials in its
# compatible sets while the reference headers carry subspecies trinomials, so without this fold 13
# species are named in compatible sets but never appear as a query, can never reciprocate, and drop
# out of the graph entirely -- which silently resolved Lacticaseibacillus paracasei "alone" when it is
# not. The fold is structural (drop everything from " subsp. "), never a substring test.
def to_species(name):
    return name.split(" subsp. ")[0].strip()

# accession -> species, from the reference headers
acc2sp = {}
for line in open(reference):
    if line.startswith(">"):
        h = line[1:].rstrip("\n")
        parts = h.split("\t")
        if len(parts) >= 2:
            acc2sp[parts[0]] = to_species(parts[1])

rows = list(csv.DictReader(open(summary), delimiter="\t"))
print(f"  queries returned: {len(rows)}")

# directed edges: query's own species -> each species surviving its rule-out
directed = collections.defaultdict(set)
for r in rows:
    own = acc2sp.get(r["query_id"])
    if not own:
        continue
    for sp in (r["compatible_species"] or "").split("|"):
        sp = to_species(sp)
        if sp and sp != own:
            directed[own].add(sp)

one_way = sum(len(v) for v in directed.values())
# symmetric: keep an edge only if both directions were observed
sym = collections.defaultdict(set)
for a, bs in directed.items():
    for b in bs:
        if a in directed.get(b, ()):
            sym[a].add(b); sym[b].add(a)
sym_edges = sum(len(v) for v in sym.values()) // 2
print(f"  directed edges: {one_way}   reciprocated (symmetric) edges: {sym_edges}")

# connected components over the symmetric graph
seen, groups = set(), []
for node in sorted(sym):
    if node in seen:
        continue
    stack, comp = [node], set()
    while stack:
        n = stack.pop()
        if n in comp:
            continue
        comp.add(n); seen.add(n)
        stack.extend(sym[n] - comp)
    if len(comp) > 1:
        groups.append(sorted(comp))
groups.sort(key=lambda g: (-len(g), g[0]))

with open(out_fp, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["group_id", "region", "n_species", "edge_density", "n_genera", "anchor_species", "members", "interpretation", "source"])
    for i, g in enumerate(groups, 1):
        genera = {s.split()[0] for s in g}
        k = len(g); poss = k * (k - 1) // 2
        act = sum(1 for j, a in enumerate(g) for b in g[j + 1:] if b in sym[a])
        dens = act / poss if poss else 1.0
        # Connected components merge A-B and B-C even when A and C are separable. Density distinguishes
        # a set that is mutually inseparable (1.0) from a chain of pairwise links, which must not be
        # reported as one indistinguishable group.
        kind = ("clique: every member inseparable from every other" if dens >= 0.999
                else "near-clique" if dens >= 0.75
                else "CHAIN: pairwise links only, NOT a mutually inseparable set")
        w.writerow([f"collapse_{region}_{i:03d}", region, k, round(dens, 4), len(genera), g[0],
                    ";".join(g), kind,
                    f"derived: reciprocal rule-out at hard 0.975 constant-rate, {region}, "
                    f"460-record / 434-species reference"])

# Denominator is distinct species after the subspecies fold (434), not the 460 reference records.
# Using the record count would understate how many species resolve alone.
n_species_total = len(set(acc2sp.values()))
singletons = n_species_total - len(seen)
print(f"  collapse groups (size>1): {len(groups)}")
print(f"  species inside a group  : {len(seen)}")
print(f"  species resolved alone  : {singletons} / {n_species_total} distinct species")
if groups:
    sizes = [len(g) for g in groups]
    print(f"  group size: median {sorted(sizes)[len(sizes)//2]}, max {max(sizes)}")
    multi = [g for g in groups if len({s.split()[0] for s in g}) > 1]
    print(f"  groups spanning >1 genus: {len(multi)} ({100*len(multi)/len(groups):.1f}%)")
    print(f"  largest group ({len(groups[0])} species): {', '.join(groups[0][:6])}"
          + (" ..." if len(groups[0]) > 6 else ""))
print(f"  wrote {out_fp}")
PY

rm -rf "$OUTDIR/_work_$REGION/un"
echo "  done: $OUTDIR/collapse_groups_$REGION.tsv"
