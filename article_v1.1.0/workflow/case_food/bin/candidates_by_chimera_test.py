#!/usr/bin/env python3
"""Undescribed candidates of one run under each chimera test and vote rule, every other step fixed.

    python candidates_by_chimera_test.py --results <classify_amplicons outdir> --queries <fasta>
        --seqtab <counts.tsv> --dada2 <chimera_tests_dada2.R output> --vsearch-tests
        <chimera_tests_vsearch.py output> --multicopy <rrn fasta> --conspecific <fasta>
        --out <table.tsv> [--vsearch PATH]

An empty compatible set is a candidate under a rule where the rule does not call it chimeric, it
matches no fallback insert (stage 3's fallback_screen_all.tsv), no rrn copy and no non-type
conspecific at the identity stage 3 searched at, read from the run's stage3.provenance.tsv
(searched here over every empty set, exhaustively, as stage 3 searches its survivors), and its
identity to the nearest type strain lies in [86.5, 98.65). The majority votes call the vote rule of
workflow/pipeline/chimera_screen.py. The run stops unless the workflow's own rule reproduces the
run's candidate count.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from classify_features_by_rank import (FAMILY_BOUNDARY, GENUS_BOUNDARY, SPECIES_BOUNDARY,  # noqa: E402
                                      UNDESCRIBED)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                                "pipeline"))
from chimera_screen import call  # noqa: E402


def majority(y, n, border=0):
    """The screen's vote rule on y chimeric and `border` borderline verdicts among n samples."""
    return call(collections.Counter({"Y": y, "?": border, "N": n - y - border})) == "chimeric"


def dada2_vote(y, n):
    return y >= n or (y > 0 and y >= (n - 1) * 0.9)


def matched(vs, queries, ref, d, tag, ident):
    fa, out = os.path.join(d, f"{tag}.fasta"), os.path.join(d, f"{tag}.tsv")
    with open(fa, "w") as fh:
        for f, s in sorted(queries.items()):
            fh.write(f">{f}\n{s}\n")
    p = subprocess.run([vs, "--usearch_global", fa, "--db", ref, "--id", ident,
                        "--maxaccepts", "0", "--maxrejects", "0", "--userout", out,
                        "--userfields", "query+target+id", "--quiet", "--no_progress"],
                       capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"FATAL: vsearch exited {p.returncode}: {p.stderr[-300:]}")
    return {l.split("\t")[0] for l in open(out) if l.strip()}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("results", "queries", "seqtab", "dada2", "vsearch-tests", "multicopy", "conspecific",
              "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--vsearch", default="vsearch")
    a = ap.parse_args()
    seq, name = {}, None
    for line in open(a.queries):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seq[name] = ""
        else:
            seq[name] += line.strip().upper()
    rd = lambda p, k: {r[k]: r for r in csv.DictReader(open(p), delimiter="\t")}
    prov = {}
    for line in open(os.path.join(a.results, "run", "stage3", "stage3.provenance.tsv")):
        k, _, v = line.rstrip("\n").partition("\t")
        prov[k] = v
    artefact_id = prov.get("artefact_identity", "")
    if not artefact_id:
        sys.exit("FATAL: the run's stage3.provenance.tsv records no artefact_identity")
    s2 = rd(os.path.join(a.results, "run", "stage2", "stage2_summary.tsv"), "query_id")
    rk = rd(os.path.join(a.results, "rank_calls", "feature_rank_calls.tsv"), "feature")
    fb = rd(os.path.join(a.results, "run", "stage3", "fallback_screen_all.tsv"), "feature")
    dd = rd(a.dada2, "sequence")
    vt = rd(a.vsearch_tests, "sequence")
    reads, samples = {}, {}
    for r in csv.DictReader(open(a.seqtab), delimiter="\t"):
        s = r["sequence"].upper()
        reads[s] = reads.get(s, 0) + int(r["count"])
        samples.setdefault(s, set()).add(r["sample"])
    empty = sorted(f for f, r in s2.items() if r["call"] == "not_assigned")
    missing = [f for f in empty if seq[f] not in dd or seq[f] not in vt]
    if missing:
        sys.exit(f"FATAL: {len(missing)} empty sets have no row in the test tables")
    with tempfile.TemporaryDirectory() as d:
        q = {f: seq[f] for f in empty}
        c_hit = matched(a.vsearch, q, a.multicopy, d, "c", artefact_id)
        d_hit = matched(a.vsearch, q, a.conspecific, d, "d", artefact_id)
    ident = {f: float(rk[f]["identity_to_type_strains"]) for f in empty}
    T = lambda x: x == "TRUE"
    V = lambda f: vt[seq[f]]
    rules = [
        ("no chimera test", lambda f: False),
        ("dada2 consensus test, defaults", lambda f: T(dd[seq[f]]["consensus"])),
        ("dada2 consensus test, allowOneOff", lambda f: T(dd[seq[f]]["consensus_oneoff"])),
        ("dada2 pooled test, defaults", lambda f: T(dd[seq[f]]["pooled"])),
        ("vsearch uchime3_denovo per sample, majority vote",
         lambda f: majority(int(V(f)["uchime3_denovo_Y"]), int(V(f)["n_samples"]))),
        ("vsearch uchime_denovo on pooled abundances", lambda f: V(f)["pooled_uchime_denovo"] == "Y"),
        ("vsearch uchime_denovo per sample, dada2 vote (0.9, one negative ignored)",
         lambda f: dada2_vote(int(V(f)["uchime_denovo_Y"]), int(V(f)["n_samples"]))),
        ("vsearch uchime_denovo per sample, majority vote, borderline counted as chimeric",
         lambda f: majority(int(V(f)["uchime_denovo_Y"]) + int(V(f)["uchime_denovo_border"]),
                            int(V(f)["n_samples"]))),
        ("vsearch uchime_denovo at abundance skew 16 per sample, majority vote",
         lambda f: majority(int(V(f)["uchime_denovo_abskew16_Y"]), int(V(f)["n_samples"]),
                            int(V(f)["uchime_denovo_abskew16_border"]))),
        ("vsearch uchime_denovo per sample, chimeric in every sample holding the variant",
         lambda f: int(V(f)["uchime_denovo_Y"]) == int(V(f)["n_samples"])),
        ("vsearch uchime_denovo per sample, majority vote (the workflow's rule)",
         lambda f: majority(int(V(f)["uchime_denovo_Y"]), int(V(f)["n_samples"]),
                            int(V(f)["uchime_denovo_border"]))),
    ]
    fam_reads = sum(reads[seq[f]] for f in rk)
    rows = []
    for nm, chim in rules:
        cand = [f for f in empty if not chim(f) and fb[f]["fallback_screen"] != "matched"
                and f not in c_hit and f not in d_hit and FAMILY_BOUNDARY <= ident[f] < SPECIES_BOUNDARY]
        sp = sum(1 for f in cand if ident[f] >= GENUS_BOUNDARY)
        rr = sum(reads[seq[f]] for f in cand)
        rows.append((nm, sum(1 for f in empty if chim(f)), len(cand), sp, len(cand) - sp,
                     sum(1 for f in cand if len(samples[seq[f]]) >= 2), rr,
                     f"{100 * rr / fam_reads:.3f}"))
    wf = sum(1 for r in rk.values() if r["outcome"] in UNDESCRIBED)
    if rows[-1][2] != wf:
        sys.exit(f"FATAL: the workflow's rule gives {rows[-1][2]} candidates here and {wf} in the run")
    with open(a.out, "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["chimera test", "empty sets called chimeric", "candidates", "species-level units",
                    "genus-level units", "candidates in two or more samples", "candidate reads",
                    "candidate share of in-family reads (%)"])
        w.writerows(rows)
    for r in rows:
        print(" | ".join(str(x) for x in r))


if __name__ == "__main__":
    main()
