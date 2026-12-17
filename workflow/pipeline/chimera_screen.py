#!/usr/bin/env python3
"""De novo chimera screen for one study, per sample, over every variant the study holds.

    python chimera_screen.py --seqtab <counts.tsv> --queries <queries.fasta> --outdir <dir>
                             [--vsearch <path>] [--jobs N]

`--seqtab` is the study's per-sample read counts as a long table with the columns `sample`,
`sequence` and `count`, one row per variant per sample in which it was observed. It covers every
variant the study holds, inside the family and outside it, because the parent of a chimera can
belong to any taxon in the sample. `--queries` is the workflow's query FASTA, and every query
sequence must be present in the table.

Each sample is screened on its own, by `vsearch --uchime_denovo` at its default parameters, with
every variant in that sample carrying its read count in that sample as its abundance. A variant is
called chimeric where more than half of the samples it occurs in call it chimeric. A sample where a
parent is absent, or holds less than the abundance skew the algorithm requires, returns a negative
verdict without testing the chimeric model, so a vote requiring near-unanimity counts those samples
against a recurrent chimera. A borderline verdict counts as not chimeric. On planted controls in the
study the article reports, counting it called one further chimera of 800 and doubled the real
sequences called chimeric, from 5 to 10 of 800. The borderline count is reported per query.

vsearch --uchime_denovo sorts its input by decreasing abundance and breaks ties by label (vsearch
2.31.0 manual), so its verdicts depend on the labels and not on the input order. Each variant is
labelled by a content hash of its sequence, so a sample's verdicts follow from its count table
alone, and each sample's input is written in the same order, so the per-sample files reproduce.

Writes:
  chimera_calls.tsv       one row per query: samples present, samples called chimeric and
                          borderline, and the call
  query_abundance.tsv     total reads per query, the abundance stage 3 orders its clustering by
  chimera_controls.tsv    the planted-control verdicts
  chimera_screen.provenance.tsv

The screen stops where it cannot call a chimera. In a table where no sample holds one variant at
twice the read count of another, no variant has a parent at the abundance skew the test requires,
and every verdict is negative. Before the real verdicts are written, synthetic two-parent chimeras of
the most abundant variants of the deepest sample that can supply them are planted in a copy of that
sample and screened. The run stops if no sample can supply one, or if none is called chimeric.
"""
import argparse
import collections
import concurrent.futures
import csv
import hashlib
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths  # noqa: E402

ABSKEW_DEFAULT = 2.0   # vsearch --uchime_denovo default, read from `vsearch --help` (2.31.0)
# The planted controls test that the screen can call a chimera on this table, and decide nothing
# about any real variant. Their constants are design choices rather than thresholds. Twelve controls
# from a sample's ten most abundant variants give several distinct parent pairs. Each side of the
# breakpoint differs between the parents at 8 or more positions, above the 3 differences per segment
# uchime_denovo requires by default, so a control is a chimera the test is built to call. A control
# is planted at one fiftieth of its rarer parent, well inside the twofold abundance skew.
N_CONTROLS = 12
CONTROL_PARENTS = 10
MIN_SEGMENT_DIFFS = 8
CONTROL_ABUNDANCE_DIVISOR = 50


def call(votes):
    """The vote rule, the one definition that the screen and two scripts of the article's food study use,
    candidates_by_chimera_test.py and chimera_crosscheck_silva.py. `votes` counts a variant's
    per-sample verdicts, Y, N and ? (borderline). The variant is chimeric where more than half of the
    samples it occurs in call it Y. A borderline verdict counts towards the samples the variant
    occurs in and never towards the chimeric ones."""
    n = sum(votes.values())
    return "chimeric" if 2 * votes.get("Y", 0) > n else "not_chimeric"


def vid(seq):
    return "v" + hashlib.sha256(seq.encode()).hexdigest()[:16]


def read_seqtab(path):
    per = collections.defaultdict(dict)
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        need = {"sample", "sequence", "count"}
        if not rd.fieldnames or not need <= set(rd.fieldnames):
            sys.exit(f"FATAL: {path} must carry the columns {sorted(need)}; found {rd.fieldnames}")
        for n, r in enumerate(rd, start=2):
            seq = r["sequence"].strip().upper().replace("U", "T")
            try:
                c = int(r["count"])
            except ValueError:
                sys.exit(f"FATAL: {path} line {n}: count {r['count']!r} is not an integer")
            if c <= 0:
                sys.exit(f"FATAL: {path} line {n}: count {c} is not positive. List a variant only "
                         "in the samples it was observed in.")
            smp = r["sample"].strip()
            if seq in per[smp]:
                sys.exit(f"FATAL: {path} lists one sequence twice in sample {smp}")
            per[smp][seq] = c
    if not per:
        sys.exit(f"FATAL: {path} holds no rows")
    return per


def read_fasta(path):
    out, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf).upper().replace("U", "T")))
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf).upper().replace("U", "T")))
    return out


def uchime(vs, items, fasta, tsv):
    """items: [(id, seq, size)]. Returns {id: verdict} with one verdict per item."""
    with open(fasta, "w", newline="\n") as fh:
        for i, s, n in sorted(items, key=lambda t: (-t[2], t[0])):
            fh.write(f">{i};size={n}\n{s}\n")
    cmd = [vs, "--uchime_denovo", fasta, "--uchimeout", tsv, "--sizein", "--quiet",
           "--no_progress"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} exited {p.returncode}: {p.stderr[-400:]}")
    calls = {}
    with open(tsv) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            calls[f[1].split(";")[0]] = f[-1]
    missing = [i for i, _, _ in items if i not in calls]
    if missing:
        raise RuntimeError(f"{fasta}: no verdict for {len(missing)} of {len(items)} sequences")
    bad = {v for v in calls.values()} - {"Y", "N", "?"}
    if bad:
        raise RuntimeError(f"{tsv}: unrecognised verdicts {sorted(bad)}")
    return calls


def screen_sample(args):
    vs, stem, smp, variants = args
    items = [(vid(s), s, n) for s, n in variants.items()]
    return smp, uchime(vs, items, f"{stem}.fasta", f"{stem}.uchime.tsv")


def planted_controls(per):
    """Synthetic two-parent chimeras from the most abundant variants of the deepest sample that can
    supply at least one. Returns (sample, controls), or (None, []) where no sample can."""
    for deep in sorted(per, key=lambda k: (-sum(per[k].values()), k)):
        top = sorted(per[deep].items(), key=lambda kv: (-kv[1], kv[0]))[:CONTROL_PARENTS]
        present = set(per[deep])
        made, seen = [], set()
        for i in range(len(top)):
            for j in range(len(top)):
                if i == j:
                    continue
                (A, nA), (B, nB) = top[i], top[j]
                if len(A) != len(B):
                    continue
                L = len(A)
                for bp in (L // 3, L // 2, 2 * L // 3):
                    dA = sum(1 for p, q in zip(A[:bp], B[:bp]) if p != q)
                    dB = sum(1 for p, q in zip(A[bp:], B[bp:]) if p != q)
                    c = A[:bp] + B[bp:]
                    if (dA < MIN_SEGMENT_DIFFS or dB < MIN_SEGMENT_DIFFS or c in present
                            or c in seen):
                        continue
                    seen.add(c)
                    made.append((c, max(1, min(nA, nB) // CONTROL_ABUNDANCE_DIVISOR),
                                 vid(A), vid(B), bp))
                    if len(made) >= N_CONTROLS:
                        return deep, made
        if made:
            return deep, made
    return None, []


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seqtab", required=True)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    work = os.path.join(a.outdir, "per_sample")
    cdir = os.path.join(a.outdir, "controls")
    for d in (work, cdir):
        if os.path.isdir(d) and os.listdir(d):
            sys.exit(f"FATAL: {d} already holds files from an earlier run. Point --outdir at an "
                     "empty directory, so no verdict file of another table is read as this one's.")
        os.makedirs(d, exist_ok=True)

    ver = paths.check_vsearch(a.vsearch)
    print(f"  chimera screen: {ver}")

    per = read_seqtab(a.seqtab)
    universe = {}
    for smp in per:
        for s in per[smp]:
            universe.setdefault(s, vid(s))
    n_cells = sum(len(v) for v in per.values())
    print(f"  chimera screen: {len(per)} samples, {len(universe)} variants, {n_cells} cells")

    # Abundance skew must be attainable somewhere, or every verdict is negative by construction.
    skewed = sum(1 for v in per.values()
                 if len(v) > 1 and max(v.values()) >= ABSKEW_DEFAULT * min(v.values()))
    if skewed == 0:
        sys.exit("FATAL: no sample holds one variant at twice the read count of another. The "
                 "de novo test requires a parent at least twice the abundance of the variant it "
                 "tests, so on this table it cannot call any variant chimeric. Supply per-sample "
                 "read counts, not occurrence counts.")

    queries = read_fasta(a.queries)
    qseq = dict(queries)
    if len(qseq) != len(queries):
        sys.exit("FATAL: the query FASTA carries a duplicated identifier")
    absent = [q for q, s in queries if s not in universe]
    if absent:
        sys.exit(f"FATAL: {len(absent)} of {len(queries)} query sequences are absent from "
                 f"{a.seqtab}, e.g. {absent[:3]}. A query the table does not hold receives no "
                 "verdict, and passing it on as non-chimeric would report an untested variant as "
                 "screened.")
    print(f"  chimera screen: all {len(queries)} queries present in the count table")

    # Planted controls run first, on a copy of the deepest sample, so a screen that calls no planted
    # chimera on this input stops the run before its verdicts are read.
    deep, ctrls = planted_controls(per)
    ctrl_rows = []
    if ctrls:
        items = [(vid(s), s, n) for s, n in per[deep].items()]
        items += [(f"planted{k}", c, n) for k, (c, n, _, _, _) in enumerate(ctrls)]
        calls = uchime(a.vsearch, items, os.path.join(cdir, "control.fasta"),
                       os.path.join(cdir, "control.uchime.tsv"))
        size_of = {vid(s): n for s, n in per[deep].items()}
        for k, (c, n, pa, pb, bp) in enumerate(ctrls):
            ctrl_rows.append((deep, f"planted{k}", "planted_chimera", n, bp, calls[f"planted{k}"]))
            for p in (pa, pb):
                ctrl_rows.append((deep, p, "parent", size_of[p], "", calls[p]))
        n_pos = sum(1 for r in ctrl_rows if r[2] == "planted_chimera" and r[5] == "Y")
        n_par = sum(1 for r in ctrl_rows if r[2] == "parent" and r[5] == "Y")
        print(f"  chimera screen: planted controls called chimeric {n_pos} of {len(ctrls)}; "
              f"parents called chimeric {n_par} of {2 * len(ctrls)}")
        if n_pos == 0:
            sys.exit("FATAL: none of the planted chimeras was called chimeric. The screen cannot "
                     "fire on this input, and its verdicts would report every variant as clean.")
    else:
        sys.exit("FATAL: no sample supplies a planted control, because no two of any sample's most "
                 "abundant variants share a length and differ enough on both sides of a "
                 "breakpoint. Whether the screen can call a chimera on this table is untested, so "
                 "no verdict is written.")

    verdicts = collections.defaultdict(collections.Counter)
    # A sample's files carry its number and as much of its name as a file name can hold.
    stem = lambda i, smp: os.path.join(work, f"{i:05d}_{re.sub('[^A-Za-z0-9._-]', '_', smp)[:80]}")      # noqa: E731
    jobs = [(a.vsearch, stem(i, smp), smp, per[smp]) for i, smp in enumerate(sorted(per), 1)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        for smp, calls in ex.map(screen_sample, jobs):
            for s in per[smp]:
                verdicts[vid(s)][calls[vid(s)]] += 1

    rows = []
    for q, s in queries:
        v = verdicts[vid(s)]
        n = sum(v.values())
        assert n > 0, q
        rows.append((q, n, v["Y"], v["?"], call(v)))
    with open(os.path.join(a.outdir, "chimera_calls.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "samples_present", "samples_chimeric", "samples_borderline", "call"])
        w.writerows(sorted(rows))
    total = collections.Counter()
    for smp in per:
        for s, n in per[smp].items():
            total[s] += n
    with open(os.path.join(a.outdir, "query_abundance.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "size"])
        w.writerows(sorted((q, total[s]) for q, s in queries))
    with open(os.path.join(a.outdir, "chimera_controls.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "id", "kind", "size", "breakpoint", "verdict"])
        w.writerows(ctrl_rows)
    n_chim = sum(1 for r in rows if r[4] == "chimeric")
    n_all_chim = sum(1 for v in verdicts.values() if call(v) == "chimeric")
    with open(os.path.join(a.outdir, "chimera_screen.provenance.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        for k, v in (("mode", "de novo, per sample"),
                     ("command", "vsearch --uchime_denovo, default parameters"),
                     ("vsearch", ver),
                     ("abundance", "read count of the variant in that sample"),
                     ("vote_rule", "chimeric where called chimeric in more than half of the "
                                   "samples the variant occurs in"),
                     ("seqtab", os.path.abspath(a.seqtab)),
                     ("samples", len(per)), ("variants_screened", len(universe)),
                     ("variants_chimeric", n_all_chim), ("queries", len(queries)),
                     ("queries_chimeric", n_chim),
                     ("control_sample", deep), ("controls_planted", len(ctrls)),
                     ("controls_called_chimeric", n_pos),
                     ("control_parents_called_chimeric", n_par)):
            w.writerow([k, v])
    print(f"  chimera screen: {n_all_chim} of {len(universe)} variants chimeric; "
          f"{n_chim} of {len(queries)} queries chimeric")


if __name__ == "__main__":
    main()
