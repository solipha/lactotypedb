#!/usr/bin/env python
"""The nearest described type strain of every novelty candidate, with its genus and species.

    python nearest_type_strain.py <stage3_dir> <reference_fasta> <region> <out_tsv>

This is a separate step because stage 3 runs the same search for its family-floor flag but asks
vsearch for `query+id` only. The identity alone answers "how far from anything described". It
cannot answer "what does it sit next to", which is the question that decides where to look for the
organism. This runs the same search with the target retained.

The identity of the two searches is asserted in code rather than stated here. Every parameter below
is copied from `stage3_novelty.sh`'s family-floor block (`--id 0.0 --maxaccepts 0 --maxrejects 0
--top_hits_only`), and the per-feature best identity this run computes is checked against the value
stage 3 deposited in `floor_identity.tsv`. A disagreement means the two searches are not the same
search and the run stops, which is what makes this a check rather than a second opinion

`--id 0.0` is not a threshold. It is the absence of one: the flag exists to surface distant
candidates, so filtering here would hide exactly the features being looked for.

Attribution is imported rather than re-implemented. Whether a nearest relative names a genus cleanly
depends on whether that species resolves alone at this region, or sits in a collapse group spanning
one genus. `attribution.neighbourhood_caller` defines that rule and `attribution.tier_of` the
tiering, and both are imported. A hand-rolled copy diverges from the original and turns a
correct result into a false alarm.

A candidate whose nearest relative is entangled abstains rather than being assigned to whichever
genus sorted first. A low attributable share therefore means the lineages cannot be placed on one
genus. It does not mean they are absent.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import paths  # noqa: E402

import attribution as H  # noqa: E402  (the attribution rule, imported not re-implemented)
from classify_features_by_rank import CANON_TSV  # noqa: E402

# Copied from stage3_novelty.sh's family-floor block. Named here so the two can be diffed.
VSEARCH_FIELDS = "query+target+id"
VSEARCH_ARGS = ["--id", "0.0", "--maxaccepts", "0", "--maxrejects", "0", "--top_hits_only"]


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:                    # never assume a subprocess succeeded
        sys.exit(f"FATAL: {cmd[0]} exited {r.returncode}\n{' '.join(cmd)}\n{r.stderr[-2000:]}")
    return r


def best_per_query(path):
    """query -> (identity, target) for its best hit. Ties resolved by the lower accession, so the
    result does not depend on the order vsearch happened to emit."""
    best = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            q, t, i = p[0].split(";")[0], p[1], float(p[2])
            cur = best.get(q)
            if cur is None or (i, ) > (cur[0], ) or (i == cur[0] and t < cur[1]):
                best[q] = (i, t)
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage3_dir")
    ap.add_argument("reference_fasta")
    ap.add_argument("region")
    ap.add_argument("out_tsv")
    # The workflow environment's vsearch, taken from PATH. The version is checked below, so an
    # unpinned binary stops the run rather than reaching the search.
    ap.add_argument("--vsearch", default="vsearch",
                    help="vsearch binary (default: the one on PATH); its version is checked")
    a = ap.parse_args()

    # vsearch writes its banner to stderr on some builds and stdout on others, so both are read
    # rather than one being assumed. An empty banner means the probe was malformed or the binary is
    # absent. The run stops there rather than passing an empty string into the version test.
    probe = run([a.vsearch, "--version"])
    banner = (probe.stderr or "") + (probe.stdout or "")
    lines = [ln for ln in banner.splitlines() if ln.strip()]
    if not lines:
        sys.exit(f"FATAL: {a.vsearch} --version produced no output on either stream")
    ver = lines[0]
    if "v2.31." not in ver:
        sys.exit(f"FATAL: vsearch must be 2.31.x, found: {ver!r}")
    print(f"  guard: {ver}")

    cand = os.path.join(a.stage3_dir, "candidates.fasta")
    floor = os.path.join(a.stage3_dir, "floor_identity.tsv")
    for p in (cand, floor, a.reference_fasta):
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            sys.exit(f"FATAL: required input missing or empty: {p}")

    hits = os.path.join(a.stage3_dir, "nearest_type_strain_hits.tsv")
    run([a.vsearch, "--usearch_global", cand, "--db", a.reference_fasta,
         *VSEARCH_ARGS, "--userout", hits, "--userfields", VSEARCH_FIELDS,
         "--threads", "8", "--quiet"])

    mine = best_per_query(hits)
    theirs = {}
    with open(floor) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                q, v = p[0].split(";")[0], float(p[1])
                if q not in theirs or v > theirs[q]:
                    theirs[q] = v

    # The check. Same search, same rows, same best identity per feature. Capable of going to FAIL, because it
    # compares two independent runs of the search rather than a run against itself.
    if set(mine) != set(theirs):
        only_mine, only_theirs = set(mine) - set(theirs), set(theirs) - set(mine)
        sys.exit(f"FATAL: the two searches cover different feature sets. Only here: "
                 f"{len(only_mine)} e.g. {sorted(only_mine)[:3]}; only in stage 3: "
                 f"{len(only_theirs)} e.g. {sorted(only_theirs)[:3]}")
    bad = [(q, mine[q][0], theirs[q]) for q in sorted(mine) if abs(mine[q][0] - theirs[q]) > 0.05]
    if bad:
        sys.exit(f"FATAL: {len(bad)} feature(s) disagree with stage 3's own family-floor identity, "
                 f"e.g. {bad[:3]}. The two searches are not the same search, so the target names "
                 f"below do not belong to the identities stage 3 published.")
    print(f"  check: {len(mine)} candidates, best identity agrees with stage 3 on every one")

    with open(CANON_TSV, newline="") as fh:
        acc2sp = {r["accession"]: r["species_binomial"] for r in csv.DictReader(fh, delimiter="\t")}
    call = H.neighbourhood_caller()

    tiers = collections.Counter()
    with open(a.out_tsv, "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "identity_to_type_strain", "best_type_strain",
                    "nearest_species", "nearest_genus", "neighbourhood_clean", "tier"])
        for q in sorted(mine):
            ident, target = mine[q]
            acc = target.split()[0].split("\t")[0]
            species = acc2sp.get(acc, "")
            genus, clean = call(acc, a.region)
            # tier_of indexes (identity, _, _, nearest, clean); the middle fields are unused here
            # and are passed as the caller's own shape rather than a convenient one.
            tier = H.tier_of(ident, genus, clean)
            tiers[tier] += 1
            w.writerow([q, f"{ident:.1f}", acc, species, genus or "", str(bool(clean)).lower(), tier])

    n = sum(tiers.values())
    print(f"  attribution at {a.region}: " + ", ".join(f"{k} {v} ({100*v/n:.1f}%)"
                                                       for k, v in sorted(tiers.items())))
    print(f"wrote {a.out_tsv}")


if __name__ == "__main__":
    main()
