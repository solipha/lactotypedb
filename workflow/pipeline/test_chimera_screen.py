#!/usr/bin/env python3
"""Known-FAIL and known-PASS cases for chimera_screen.py, on real type-strain V3-V4 inserts.

    python workflow/pipeline/test_chimera_screen.py      (or under pytest)

`bash src/run.sh test` runs it with the build's other suites. It needs vsearch v2.31 on PATH.

The inputs have the shape the workflow passes: a tab-separated count table with the columns sample,
sequence and count, and a query FASTA. Parents are LactoTypeDB V3-V4 inserts of two genera, the
chimera is the first part of one joined to the rest of the other, and a third genus's insert is a
real non-chimeric sequence at the chimera's abundance.

  1. A chimera at one fiftieth of its parents is called chimeric, and the parents and the third
     insert are not.
  2. A table carrying every count as 1 stops the run, because no parent can reach the abundance
     skew the de novo test requires.
  3. A query absent from the count table stops the run.
  4. A copy of the screen that writes every per-sample abundance as 1 stops at the planted-control
     guard, so the guard reaches FAIL on a screen that cannot call a chimera.
  5. A table whose samples cannot supply a planted control stops the run.
  6. The vote rule, run end to end. A chimera called in one of the two samples it occurs in is not
     chimeric, and one called in two of three is. A rule counting half the samples, or any one
     sample, as enough fails this case.
  7. The vote rule on the per-sample verdict counts the screen builds. A borderline verdict counts
     towards the samples present and never towards the chimeric ones, so a rule that counts
     borderline verdicts as chimeric fails this case.
"""
import collections
import csv
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCREEN = os.path.join(HERE, "chimera_screen.py")


def vsearch():
    v = shutil.which("vsearch")
    if not v:
        sys.exit("FATAL: vsearch is not on PATH. Activate the workflow environment.")
    return v


def inserts():
    """Three V3-V4 inserts of three genera, chosen so each pair differs on both sides of 200."""
    sys.path.insert(0, os.path.dirname(HERE))
    import paths
    ref = os.path.join(paths.DB_OUTPUT_ROOT, "regions", "reference", "V3-V4.fasta")
    recs, name = [], None
    for line in open(ref):
        if line.startswith(">"):
            name = line[1:].split("|")[0]
            recs.append([name, ""])
        else:
            recs[-1][1] += line.strip().upper()
    by_genus = {}
    for n, s in recs:
        by_genus.setdefault(n.split()[0].split("_")[0], s)
    picks = []
    for g in sorted(by_genus):
        s = by_genus[g]
        if all(len(s) == len(p) and sum(a != b for a, b in zip(s[:200], p[:200])) >= 8
               and sum(a != b for a, b in zip(s[200:], p[200:])) >= 8 for _, p in picks):
            picks.append((g, s))
        if len(picks) == 3:
            return picks
    sys.exit("FATAL: fewer than three suitably divergent inserts in the reference")


def write_inputs(d, rows, queries):
    st = os.path.join(d, "seqtab.tsv")
    with open(st, "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "sequence", "count"])
        w.writerows(rows)
    qf = os.path.join(d, "queries.fasta")
    with open(qf, "w", newline="\n") as fh:
        for q, s in queries:
            fh.write(f">{q}\n{s}\n")
    return st, qf


def run(d, st, qf, screen=SCREEN):
    # A broken copy of the screen runs from a temporary folder, so workflow/, which holds the paths
    # module the screen imports, is put on PYTHONPATH.
    pp = os.pathsep.join(p for p in (os.path.dirname(HERE), os.environ.get("PYTHONPATH", "")) if p)
    return subprocess.run([sys.executable, screen, "--seqtab", st, "--queries", qf,
                           "--outdir", os.path.join(d, "out"), "--vsearch", vsearch(),
                           "--jobs", "2"], capture_output=True, text=True,
                          env=dict(os.environ, PYTHONPATH=pp))


def calls(d):
    with open(os.path.join(d, "out", "chimera_calls.tsv"), newline="") as fh:
        return {r["feature"]: r["call"] for r in csv.DictReader(fh, delimiter="\t")}


def test_chimera_called_and_real_sequences_kept():
    (ga, A), (gb, B), (gc, C) = inserts()
    chim = A[:200] + B[200:]
    with tempfile.TemporaryDirectory() as d:
        rows = [("site 1/spring", A, 1000), ("site 1/spring", B, 500), ("site 1/spring", chim, 10), ("site 1/spring", C, 10),
                ("s2", A, 800), ("s2", B, 300), ("s2", chim, 6)]
        st, qf = write_inputs(d, rows, [("parent_a", A), ("parent_b", B), ("chimera", chim),
                                        ("third_genus", C)])
        p = run(d, st, qf)
        assert p.returncode == 0, p.stderr
        c = calls(d)
        assert c == {"parent_a": "not_chimeric", "parent_b": "not_chimeric",
                     "chimera": "chimeric", "third_genus": "not_chimeric"}, c


def test_flat_abundance_stops():
    (ga, A), (gb, B), (gc, C) = inserts()
    chim = A[:200] + B[200:]
    with tempfile.TemporaryDirectory() as d:
        rows = [("s1", A, 1), ("s1", B, 1), ("s1", chim, 1), ("s2", A, 1), ("s2", chim, 1)]
        st, qf = write_inputs(d, rows, [("parent_a", A), ("chimera", chim)])
        p = run(d, st, qf)
        assert p.returncode != 0 and "twice the read count" in p.stderr, (p.returncode, p.stderr)
        assert not os.path.exists(os.path.join(d, "out", "chimera_calls.tsv"))


def test_query_absent_from_table_stops():
    (ga, A), (gb, B), (gc, C) = inserts()
    with tempfile.TemporaryDirectory() as d:
        rows = [("s1", A, 1000), ("s1", B, 500)]
        st, qf = write_inputs(d, rows, [("parent_a", A), ("not_in_table", C)])
        p = run(d, st, qf)
        assert p.returncode != 0 and "absent from" in p.stderr, (p.returncode, p.stderr)


def test_planted_control_guard_fires_on_a_crippled_screen():
    (ga, A), (gb, B), (gc, C) = inserts()
    chim = A[:200] + B[200:]
    src = open(SCREEN).read()
    line = '            fh.write(f">{i};size={n}\\n{s}\\n")\n'
    assert src.count(line) == 1, "the abundance line of uchime() has moved; update this test"
    with tempfile.TemporaryDirectory() as d:
        crippled = os.path.join(d, "chimera_screen_size1.py")
        open(crippled, "w").write(src.replace(line, line.replace("{n}", "1")))
        rows = [("s1", A, 1000), ("s1", B, 500), ("s1", chim, 10), ("s2", A, 800), ("s2", B, 300)]
        st, qf = write_inputs(d, rows, [("parent_a", A), ("chimera", chim)])
        p = run(d, st, qf, screen=crippled)
        assert p.returncode != 0 and "none of the planted chimeras" in p.stderr, (p.returncode, p.stderr)
        assert not os.path.exists(os.path.join(d, "out", "chimera_calls.tsv"))


def test_no_constructible_control_stops():
    (ga, A), (gb, B), (gc, C) = inserts()
    with tempfile.TemporaryDirectory() as d:
        # one variant per sample: no sample holds two parents to build a control from
        rows = [("s1", A, 1000), ("s2", B, 500), ("s3", C, 20), ("s3", C[:-1], 1)]
        st, qf = write_inputs(d, rows, [("parent_a", A), ("third_genus", C)])
        p = run(d, st, qf)
        assert p.returncode != 0 and "no sample supplies a planted control" in p.stderr, \
            (p.returncode, p.stderr)


def test_vote_needs_more_than_half_of_the_samples():
    (ga, A), (gb, B), (gc, C) = inserts()
    chim1, chim2 = A[:200] + B[200:], B[:200] + A[200:]
    with tempfile.TemporaryDirectory() as d:
        # s1 and s3 hold both parents, so each calls a chimera present in it; s2 holds neither
        # parent, so it calls neither. chim1 is called in 1 of 2 samples and chim2 in 2 of 3.
        rows = [("s1", A, 1000), ("s1", B, 500), ("s1", chim1, 10), ("s1", chim2, 10),
                ("s2", C, 1000), ("s2", chim1, 6), ("s2", chim2, 6),
                ("s3", A, 900), ("s3", B, 400), ("s3", chim2, 8)]
        st, qf = write_inputs(d, rows, [("one_of_two", chim1), ("two_of_three", chim2)])
        p = run(d, st, qf)
        assert p.returncode == 0, p.stderr
        with open(os.path.join(d, "out", "chimera_calls.tsv"), newline="") as fh:
            rows = {r["feature"]: r for r in csv.DictReader(fh, delimiter="\t")}
        votes = {f: (r["samples_chimeric"], r["samples_present"]) for f, r in rows.items()}
        assert votes == {"one_of_two": ("1", "2"), "two_of_three": ("2", "3")}, votes
        c = {f: r["call"] for f, r in rows.items()}
        assert c == {"one_of_two": "not_chimeric", "two_of_three": "chimeric"}, c


def test_borderline_votes_never_count_as_chimeric():
    spec = importlib.util.spec_from_file_location("chimera_screen", SCREEN)
    screen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(screen)

    def v(**k):
        return collections.Counter({x.replace("B", "?"): n for x, n in k.items()})

    cases = [(v(Y=1, B=1), "not_chimeric"), (v(Y=1, B=2), "not_chimeric"),
             (v(Y=1, N=1), "not_chimeric"), (v(Y=2, B=1), "chimeric"), (v(Y=2, N=1), "chimeric"),
             (v(N=1, B=3), "not_chimeric"), (v(Y=1), "chimeric")]
    got = [screen.call(x) for x, _ in cases]
    assert got == [want for _, want in cases], list(zip(cases, got))


if __name__ == "__main__":
    for t in (test_chimera_called_and_real_sequences_kept, test_flat_abundance_stops,
              test_query_absent_from_table_stops, test_planted_control_guard_fires_on_a_crippled_screen,
              test_no_constructible_control_stops, test_vote_needs_more_than_half_of_the_samples,
              test_borderline_votes_never_count_as_chimeric):
        t()
        print(f"PASS {t.__name__}")
