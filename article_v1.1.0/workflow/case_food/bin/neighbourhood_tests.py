#!/usr/bin/env python3
"""Tests of whether one neighbourhood's share of the candidates reflects biology or the method.

    python neighbourhood_tests.py --results <classify_amplicons outdir> --seqtab <counts.tsv>
                                  --taxonomy <variant taxonomy.tsv> --queries <queries.fasta>
                                  --outdir <dir> [--genus Dellaglioa] [--region V3-V4]
                                  [--vsearch PATH] [--submitted-results <v1.0.0 outdir>]

For the named genus, against every other genus:

0. With --submitted-results, the effect of the chimera screen: the candidates of a run without the
   screen, the submitted v1.0.0 run of the same queries, those nearest that genus, and how many of
   those the screen calls chimeric in this run.
1. Identity to the nearest described type strain of the candidates nearest that genus.
2. Coverage: non-type conspecific sequences and assemblies per type strain of the genus, against the
   family median, and the rrn copies its representative type genomes contribute to the multicopy set.
   The sequences are the benchmark the false-novelty test scores, the rows of
   `outputs/classifier/validation/conspecific_benchmark.tsv` that read benchmark=yes, each counted
   under the species of the type genome closest to its assembly.
3. Sink test. Each reference insert at the region, cut to the query frame, is searched against the
   inserts of every other genus with its own genus withheld. A genus attracting held-out queries out
   of proportion to its share of the reference records would draw unrelated sequences to it.
4. Abundance. Spearman rank correlation, across genera, between each genus's share of the study's
   family reads and its count of candidates.

`--taxonomy` carries one row per variant with the columns `sequence` and `Genus`, the study's own
genus label, used only for the read shares of test 4.
"""
import argparse
import collections
import csv
import hashlib
import os
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE
while not os.path.isfile(os.path.join(REPO, "src", "version.py")):
    REPO = os.path.dirname(REPO)
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "workflow"))
import version  # noqa: E402
from classify_features_by_rank import UNDESCRIBED  # noqa: E402

# The outcome values the submitted run wrote, under tag v1.0.0, for the same two classes.
SUBMITTED_UNDESCRIBED = ("novel_species", "novel_genus")


def quart(xs):
    xs = sorted(xs)
    if len(xs) < 2:
        return f"n={len(xs)}"
    q = statistics.quantiles(xs, n=4)
    return (f"n={len(xs)} min {xs[0]:.1f} q1 {q[0]:.1f} median {statistics.median(xs):.1f} "
            f"q3 {q[2]:.1f} max {xs[-1]:.1f}")


def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r, i = [0.0] * len(v), 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(a, b):
    ra, rb = ranks(a), ranks(b)
    ma, mb = statistics.mean(ra), statistics.mean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    return num / (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True)
    ap.add_argument("--seqtab", required=True)
    ap.add_argument("--taxonomy", required=True)
    ap.add_argument("--queries", required=True, help="the query FASTA the run classified")
    ap.add_argument("--genus", default="Dellaglioa")
    ap.add_argument("--region", default="V3-V4")
    ap.add_argument("--trim-start", type=int, default=1)
    ap.add_argument("--trim-end", type=int, default=6)
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--submitted-results", default=None,
                    help="classify_amplicons outdir of a run without the chimera screen over the same "
                         "queries, holding rank_calls/feature_rank_calls.tsv and "
                         "run/stage3/nearest_type_strain.tsv (the worked example under tag v1.0.0)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    G = a.genus
    summary = []

    def record(test, quantity, value):
        summary.append((test, quantity, value))

    qseq = {}
    name = None
    for line in open(a.queries):
        if line.startswith(">"):
            name = line[1:].split()[0]
            qseq[name] = ""
        else:
            qseq[name] += line.strip().upper()
    rk = {r["feature"]: r for r in csv.DictReader(
        open(os.path.join(a.results, "rank_calls", "feature_rank_calls.tsv")), delimiter="\t")}
    nts = {r["feature"]: r for r in csv.DictReader(
        open(os.path.join(a.results, "run", "stage3", "nearest_type_strain.tsv")), delimiter="\t")}
    cand = [f for f, r in rk.items() if r["outcome"] in UNDESCRIBED]
    missing = [f for f in cand if f not in nts]
    if missing:
        sys.exit(f"FATAL: {len(missing)} candidates have no nearest-type-strain row")

    if a.submitted_results:
        print(f"== 0. the chimera screen against {a.submitted_results}")
        calls_fp = os.path.join(a.results, "chimera", "chimera_calls.tsv")
        if not os.path.isfile(calls_fp):
            sys.exit(f"FATAL: {calls_fp} is absent; this run was made without --seqtab")
        sub_fp = {"rank": ("rank_calls", "feature_rank_calls.tsv"),
                  "nearest": ("run", "stage3", "nearest_type_strain.tsv"),
                  "stage1": ("run", "stage1_all.tsv")}
        sub_fp = {k: os.path.join(a.submitted_results, *v) for k, v in sub_fp.items()}
        absent = sorted(p for p in sub_fp.values() if not os.path.isfile(p))
        if absent:
            sys.exit(f"FATAL: the submitted run lacks {absent}")
        cc = {r["feature"]: r["call"] for r in csv.DictReader(open(calls_fp), delimiter="\t")}
        sub_rk = {r["feature"]: r for r in csv.DictReader(open(sub_fp["rank"]), delimiter="\t")}
        sub_nts = {r["feature"]: r for r in csv.DictReader(open(sub_fp["nearest"]), delimiter="\t")}
        # A run with the screen records each variant's chimera votes, and a run without it records
        # not_applied or, under tag v1.0.0, carries no such column.
        if any(r.get("chimera_samples_called", "not_applied") != "not_applied" for r in sub_rk.values()):
            sys.exit("FATAL: the submitted run applied the chimera screen; pass a run made without it")
        # Each step 1 table lists every query of its run, so equal sets mean one query set. The
        # submitted rank table then covers that run's in-family variants, which may differ from
        # this run's by the few that step 1's batching moves across the family boundary.
        def stage1(fp):
            return {r["feature"]: r["verdict"] for r in csv.DictReader(open(fp), delimiter="\t")}
        s1_here = stage1(os.path.join(a.results, "run", "stage1_all.tsv"))
        s1_sub = stage1(sub_fp["stage1"])
        if set(s1_sub) != set(s1_here):
            sys.exit(f"FATAL: the two runs classified different query sets ({len(set(s1_sub) ^ set(s1_here))} "
                     f"queries differ)")
        sub_in = {f for f, v in s1_sub.items() if v == "in_family"}
        if set(sub_rk) != sub_in:
            only_rk, only_s1 = sorted(set(sub_rk) - sub_in), sorted(sub_in - set(sub_rk))
            sys.exit(f"FATAL: the submitted rank table and its step 1 table disagree on "
                     f"{len(only_rk) + len(only_s1)} variants: {len(only_rk)} only in the rank table, "
                     f"e.g. {only_rk[:3]}, and {len(only_s1)} called in family by step 1 alone, e.g. "
                     f"{only_s1[:3]}; the rank table is not that run's whole output")
        sub_cand = [f for f, r in sub_rk.items() if r["outcome"] in SUBMITTED_UNDESCRIBED]
        missing = [f for f in sub_cand if f not in sub_nts or f not in cc]
        if missing:
            sys.exit(f"FATAL: {len(missing)} submitted candidates have no nearest-type-strain row or "
                     f"no chimera call, e.g. {missing[:3]}")
        sub_g = [f for f in sub_cand if sub_nts[f]["nearest_genus"] == G]
        sub_chim = [f for f in sub_g if cc[f] == "chimeric"]
        print(f"  submitted run: {len(sub_cand)} candidates, {len(sub_g)} nearest {G}, "
              f"{len(sub_chim)} of those called chimeric here")
        record("0 chimera screen", f"candidates without the screen, and those nearest {G}",
               f"{len(sub_cand):,}; {len(sub_g):,}")
        record("0 chimera screen", f"of the {len(sub_g):,}, called chimeric by the screen", f"{len(sub_chim):,}")

    print(f"== 1. identity to the nearest described type strain, {len(cand)} candidates")
    near = [float(nts[f]["identity_to_type_strain"]) for f in cand if nts[f]["nearest_genus"] == G]
    other = [float(nts[f]["identity_to_type_strain"]) for f in cand if nts[f]["nearest_genus"] != G]
    print(f"  nearest {G}: {quart(near)}")
    print(f"  nearest any other genus: {quart(other)}")
    record("1 identity", f"candidates nearest {G}", quart(near))
    record("1 identity", "candidates nearest any other genus", quart(other))

    print(f"\n== 2. coverage of {G}")
    bench = os.path.join(REPO, "outputs", "classifier", "validation", "conspecific_benchmark.tsv")
    by_sp, asm_sp = collections.defaultdict(set), collections.defaultdict(set)
    for r in csv.DictReader(open(bench), delimiter="\t"):
        if r["benchmark"] == "yes":
            by_sp[r["closest_species"]].add(r["seqid"])
            asm_sp[r["closest_species"]].add(r["assembly"])
    if not by_sp:
        sys.exit(f"FATAL: {bench} marks no sequence benchmark=yes")
    reps = list(csv.DictReader(open(os.path.join(REPO, version.OUTPUT_ROOT, "tables",
                                                 "representative_genome.csv"))))
    names = sorted({r["name"] for r in reps})
    # A label outside the type strains' names would drop its sequences from every count below.
    stray = sorted(set(by_sp) - set(names))
    if stray:
        sys.exit(f"FATAL: {len(stray)} benchmark species are not representative type genomes' names, "
                 f"e.g. {stray[:3]}")
    print(f"  benchmark sequences {sum(len(v) for v in by_sp.values())} under {len(by_sp)} type strains")
    for s in names:
        if s.split()[0] == G:
            print(f"  {s}: conspecific sequences {len(by_sp.get(s, ()))}, assemblies "
                  f"{len(asm_sp.get(s, ()))}")
            record("2 coverage", f"{s}, non-type conspecific sequences (assemblies)",
                   f"{len(by_sp.get(s, ()))} ({len(asm_sp.get(s, ()))})")
    with_any = [len(by_sp[s]) for s in names if by_sp.get(s)]
    print(f"  family: {len(with_any)} of {len(names)} type strains carry a conspecific; median "
          f"sequences among those {statistics.median(with_any)}")
    record("2 coverage", "representative type genomes carrying any conspecific, and their median "
           "sequences",
           f"{len(with_any)} of {len(names)}; median {statistics.median(with_any):g}")
    mc = collections.Counter()
    for line in open(os.path.join(REPO, "workflow", "refs", "multicopy_rrn.fasta")):
        if line.startswith(">"):
            mc[" ".join(line[1:].split("|", 1)[1].split()[1:3])] += 1
    for s in sorted(mc):
        if s.split()[0] == G:
            print(f"  multicopy set, {s}: {mc[s]} copies")
            record("2 coverage", f"{s}, rrn copies in the multicopy set", mc[s])
    print(f"  multicopy set, family median copies per species {statistics.median(mc.values())}")
    record("2 coverage", "multicopy set, species with exactly one copy",
           f"{sum(1 for v in mc.values() if v == 1)} of {len(mc)}; median {statistics.median(mc.values()):g}")

    print(f"\n== 3. sink test at {a.region}, own genus withheld")
    ref = os.path.join(REPO, version.OUTPUT_ROOT, "regions", "reference", f"{a.region}.fasta")
    seqs, cur = {}, None
    for line in open(ref):
        if line.startswith(">"):
            cur = line[1:].strip()
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    recs = []
    for n in sorted(seqs):
        s = "".join(seqs[n]).upper()
        recs.append((f"r{len(recs)}", n.split("|")[0].split()[0].split("_")[0],
                     s[a.trim_start:len(s) - a.trim_end]))
    gen_n = collections.Counter(g for _, g, _ in recs)
    weight = collections.Counter()
    work = os.path.join(a.outdir, "sink")
    os.makedirs(work, exist_ok=True)
    for gq in sorted(gen_n):
        qf, df, out = (os.path.join(work, x) for x in ("q.fa", "d.fa", f"{gq}.tsv"))
        with open(qf, "w") as fq, open(df, "w") as fd:
            for i, g, t in recs:
                (fq if g == gq else fd).write(f">{i}|{g}\n{t}\n")
        p = subprocess.run([a.vsearch, "--usearch_global", qf, "--db", df, "--id", "0.5",
                            "--maxaccepts", "0", "--maxrejects", "0", "--top_hits_only",
                            "--userout", out, "--userfields", "query+target+id", "--quiet",
                            "--no_progress"], capture_output=True, text=True)
        if p.returncode != 0:
            sys.exit(f"FATAL: vsearch exited {p.returncode}: {p.stderr[-300:]}")
        best = {}
        for line in open(out):
            q, t, i = line.rstrip("\n").split("\t")
            i, tg = float(i), t.split("|")[1]
            if q not in best or i > best[q][0]:
                best[q] = (i, {tg})
            elif i == best[q][0]:
                best[q][1].add(tg)
        for q, (i, gs) in best.items():
            for tg in gs:
                weight[tg] += 1 / len(gs)
    tw, tr = sum(weight.values()), sum(gen_n.values())
    none = sorted(g for g in gen_n if weight[g] == 0)
    print(f"  held-out queries {tr}; {G}: records {gen_n[G]}, nearest-genus share "
          f"{100 * weight[G] / tw:.2f}%, record share {100 * gen_n[G] / tr:.2f}%; genera "
          f"attracting no held-out query: {len(none)} of {len(gen_n)}")
    record("3 held-out nearest genus", f"queries whose nearest other-genus insert is {G}",
           f"{weight[G]:g} of {tr}")
    record("3 held-out nearest genus", "genera that are the nearest for no held-out query",
           f"{len(none)} of {len(gen_n)}")

    print("\n== 4. candidate count against read share, by genus")
    fid = {s: f for f, s in qseq.items()}
    genus_of = {}
    for r in csv.DictReader(open(a.taxonomy), delimiter="\t"):
        f = fid.get(r["sequence"].upper())
        if f:
            genus_of[f] = r["Genus"]
    reads = collections.Counter()
    for r in csv.DictReader(open(a.seqtab), delimiter="\t"):
        f = fid.get(r["sequence"].upper())
        if f in rk:
            reads[genus_of.get(f, "")] += int(r["count"])
    cg = collections.Counter(nts[f]["nearest_genus"] for f in cand)
    gs = sorted(g for g in set(cg) | set(reads) if g in gen_n)
    rho = spearman([reads.get(g, 0) for g in gs], [cg.get(g, 0) for g in gs])
    tot = sum(reads.values())
    print(f"  genera {len(gs)}; Spearman rho {rho:.2f}; {G} read share "
          f"{100 * reads.get(G, 0) / tot:.1f}%, candidate share {100 * cg.get(G, 0) / len(cand):.1f}%")
    record("4 abundance", "Spearman rho, read share by the survey's genus label against candidate "
           "count by the genus of the nearest type strain",
           f"{rho:.2f} over {len(gs)} genera")
    record("4 abundance", f"{G} share of in-family reads", f"{100 * reads.get(G, 0) / tot:.1f}%")
    record("4 abundance", f"{G} share of candidates", f"{100 * cg.get(G, 0) / len(cand):.1f}%")
    with open(os.path.join(a.outdir, "neighbourhood_tests.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["test", "quantity", "value"])
        w.writerows(summary)


if __name__ == "__main__":
    main()
