#!/usr/bin/env python3
"""Two checks of the worked example's de novo chimera calls that use no abundance, and the parents
behind each call.

    python chimera_crosscheck_silva.py --results <classify_amplicons outdir> --queries <fasta>
        --vsearch-tests <chimera_tests_vsearch.py output> --silva <SILVA training set .fa.gz>
        --outdir <dir> [--vsearch PATH] [--threads N]

Exact occurrence. Each query is looked for, letter for letter, inside every SILVA record on both
strands. Candidate positions come from a 20-nt anchor and every hit is confirmed by string equality,
so no aligner heuristic decides a hit. A query found verbatim in a SILVA record was sequenced
independently of this study, and a chimera call on it is a likely false call. Controls cut from
SILVA records, unmodified, with one substitution, shuffled and reverse-complemented, must give the
same result as a brute-force search of every record, or the run stops.

Reference mode. vsearch --uchime_ref tests every query against the same records. Positive controls
are exact two-parent chimeras of queries found verbatim in SILVA, drawn from different step 1
genera, with each segment differing between its parents at MIN_SEGMENT_DIFFS or more positions, the
rule of chimera_calibration.py. No control occurs in a SILVA record or among the queries.

Parents. For each in-family query the screen calls chimeric, the most frequent parent pair among its
per-sample UCHIME models, read from the screen's per_sample output. A parent counts as inside the
family where step 1 kept it there.

Writes in <outdir>: exact_occurrence.tsv, reference_uchime.tsv and reference_uchime.log (vsearch's
output), controls.tsv, parents.tsv, crosscheck_table.tsv (the rows of the supplement's cross-check
table, block by block), crosscheck_summary.tsv (each count, as quantity and value) and
crosscheck.provenance.tsv.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import multiprocessing
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "pipeline"))
from chimera_calibration import MIN_SEGMENT_DIFFS  # noqa: E402
from chimera_screen import call, vid  # noqa: E402

ANCHOR = 20
SEED = 100
N_EXACT_CONTROL_RECORDS = 6
N_REFERENCE_CONTROLS = 50
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf).upper()))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def read_silva(path):
    taxa, seqs, buf = [], [], None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if buf is not None:
                    seqs.append("".join(buf).upper().replace("U", "T"))
                taxa.append(line[1:])
                buf = []
            else:
                buf.append(line)
    if buf is not None:
        seqs.append("".join(buf).upper().replace("U", "T"))
    if len(taxa) != len(seqs):
        sys.exit("FATAL: the SILVA file has headers and sequences out of step")
    return taxa, seqs


_ANCHORS = None
_RECORDS = None


def _init(anchors, records):
    global _ANCHORS, _RECORDS
    _ANCHORS, _RECORDS = anchors, records


def _scan(span):
    hits = []
    for i in range(*span):
        s = _RECORDS[i]
        for p in range(len(s) - ANCHOR + 1):
            cands = _ANCHORS.get(s[p:p + ANCHOR])
            if cands is None:
                continue
            for qid, strand, q in cands:
                if s.startswith(q, p):
                    hits.append((qid, i, strand))
    return hits


def exact_search(queries, records, threads):
    """{query id: [(record index, strand)]} for every query found verbatim in a record."""
    anchors = collections.defaultdict(list)
    for qid, q in queries:
        if len(q) < ANCHOR:
            sys.exit(f"FATAL: {qid} is shorter than the {ANCHOR}-nt anchor")
        anchors[q[:ANCHOR]].append((qid, "+", q))
        r = rc(q)
        anchors[r[:ANCHOR]].append((qid, "-", r))
    step = max(1, len(records) // (threads * 8))
    spans = [(i, min(i + step, len(records))) for i in range(0, len(records), step)]
    ctx = multiprocessing.get_context("fork")
    with ctx.Pool(threads, initializer=_init, initargs=(dict(anchors), records)) as pool:
        parts = pool.map(_scan, spans)
    out = collections.defaultdict(list)
    for part in parts:
        for qid, i, strand in part:
            out[qid].append((i, strand))
    return {k: sorted(v) for k, v in out.items()}


def brute_force(seq, records):
    r = rc(seq)
    return any(seq in s for s in records), any(r in s for s in records)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("results", "queries", "vsearch-tests", "silva", "outdir"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rng = random.Random(SEED)

    # The run's queries, their step 1 and step 2 results and the screen's calls.
    queries = read_fasta(a.queries)
    seq_of = dict(queries)
    if len(seq_of) != len(queries):
        sys.exit("FATAL: a query id repeats in the query FASTA")
    s1 = {r["feature"]: r for r in tsv(os.path.join(a.results, "run", "stage1_all.tsv"))}
    s2 = {r["query_id"]: r["call"] for r in tsv(os.path.join(a.results, "run", "stage2",
                                                             "stage2_summary.tsv"))}
    calls = {r["feature"]: r for r in tsv(os.path.join(a.results, "chimera", "chimera_calls.tsv"))}
    if not set(s2) <= set(seq_of) or set(calls) != set(seq_of):
        sys.exit("FATAL: the step 2 table or the chimera calls do not match the query FASTA")
    fam = sorted(s2)
    vt = {r["sequence"].upper(): r for r in tsv(a.vsearch_tests)}
    if not all(seq_of[f] in vt for f in seq_of):
        sys.exit("FATAL: a query is missing from the vsearch test table")
    vote = lambda y, n: call(collections.Counter({"Y": y, "N": n - y}))
    skew2 = {f: vote(int(vt[seq_of[f]]["uchime_denovo_Y"]), int(vt[seq_of[f]]["n_samples"])) for f in seq_of}
    skew16 = {f: vote(int(vt[seq_of[f]]["uchime_denovo_abskew16_Y"]), int(vt[seq_of[f]]["n_samples"]))
              for f in seq_of}
    disagree = [f for f in seq_of if skew2[f] != calls[f]["call"]]
    if disagree:
        sys.exit(f"FATAL: the vsearch test table and the run's screen disagree on {len(disagree)} queries")

    taxa, records = read_silva(a.silva)
    print(f"queries {len(queries)} ({len(fam)} in-family); SILVA records {len(records)}")

    # Exact occurrence, with controls checked against a brute-force search.
    family = lambda t: t.split(";")[4] if len(t.split(";")) > 4 else ""
    qlen = collections.Counter(len(s) for s in seq_of.values()).most_common(1)[0][0]
    pool = [i for i, t in enumerate(taxa) if family(t) == "Lactobacillaceae" and len(records[i]) >= qlen]
    ctrl = []
    for k, i in enumerate(rng.sample(pool, N_EXACT_CONTROL_RECORDS)):
        while True:
            off = rng.randrange(0, len(records[i]) - qlen + 1)
            frag = records[i][off:off + qlen]
            if set(frag) <= set("ACGT"):
                break
        sub = list(frag)
        mid = qlen // 2
        sub[mid] = rng.choice([b for b in "ACGT" if b != sub[mid]])
        shuf = list(frag)
        rng.shuffle(shuf)
        for kind, s in (("unmodified", frag), ("one substitution", "".join(sub)),
                        ("shuffled", "".join(shuf)), ("reverse complement", rc(frag))):
            ctrl.append((f"exact_control_{k}_{kind.replace(' ', '_')}", kind, s))
    hits = exact_search(queries + [(c[0], c[2]) for c in ctrl], records, a.threads)
    control_rows, bad, outcomes = [], 0, set()
    for cid, kind, s in ctrl:
        plus, minus = brute_force(s, records)
        got = {st for _, st in hits.get(cid, [])}
        ok = ("+" in got) == plus and ("-" in got) == minus
        bad += not ok
        outcomes.add(plus or minus)
        control_rows.append((cid, "exact occurrence", kind, f"plus={plus} minus={minus}",
                             f"plus={'+' in got} minus={'-' in got}", "agree" if ok else "DISAGREE"))
    if bad:
        sys.exit(f"FATAL: {bad} exact-occurrence controls disagree with the brute-force search")
    if outcomes != {True, False}:
        sys.exit("FATAL: the exact-occurrence controls hold no found and not-found pair, so they test nothing")
    with open(os.path.join(a.outdir, "exact_occurrence.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "step2_call", "denovo_call", "silva_records", "strands", "silva_genera"])
        for f in sorted(seq_of):
            hs = hits.get(f, [])
            gen = sorted({taxa[i].split(";")[5] if len(taxa[i].split(";")) > 5 else "" for i, _ in hs})
            w.writerow([f, s2.get(f, "released_step1"), calls[f]["call"], len(hs),
                        "".join(sorted({st for _, st in hs})), "|".join(gen)])
    exact = {f for f in seq_of if hits.get(f)}

    # Reference mode, with positive controls built from queries found verbatim in SILVA.
    genus = lambda f: s1[f]["genus"] if f in s1 else ""
    donors = sorted(f for f in exact if f in s2 and genus(f) not in ("", "NA"))
    query_seqs = set(seq_of.values())
    refctl, tries = [], 0
    while len(refctl) < N_REFERENCE_CONTROLS and tries < 100000 and len(donors) >= 2:
        tries += 1
        fa_, fb_ = rng.sample(donors, 2)
        A, B = seq_of[fa_], seq_of[fb_]
        if genus(fa_) == genus(fb_) or len(A) != len(B):
            continue
        bp = rng.randrange(MIN_SEGMENT_DIFFS, len(A) - MIN_SEGMENT_DIFFS)
        if (sum(x != y for x, y in zip(A[:bp], B[:bp])) < MIN_SEGMENT_DIFFS
                or sum(x != y for x, y in zip(A[bp:], B[bp:])) < MIN_SEGMENT_DIFFS):
            continue
        c = A[:bp] + B[bp:]
        if c in query_seqs or any(c == r[1] for r in refctl):
            continue
        refctl.append((f"reference_control_{len(refctl)}", c, fa_, fb_, bp))
    found = exact_search([(r[0], r[1]) for r in refctl], records, a.threads)
    refctl = [r for r in refctl if r[0] not in found]
    if not refctl:
        sys.exit("FATAL: no reference-mode control could be built")
    with tempfile.TemporaryDirectory(dir=a.outdir) as d:
        db = os.path.join(d, "silva_records.fasta")
        with open(db, "w", newline="\n") as fh:
            for i, s in enumerate(records):
                fh.write(f">s{i}\n{s}\n")
        qfa = os.path.join(d, "reference_queries.fasta")
        with open(qfa, "w", newline="\n") as fh:
            for f in sorted(seq_of):
                fh.write(f">{f}\n{seq_of[f]}\n")
            for r in refctl:
                fh.write(f">{r[0]}\n{r[1]}\n")
        out = os.path.join(a.outdir, "reference_uchime.tsv")
        cmd = [a.vsearch, "--uchime_ref", qfa, "--db", db, "--uchimeout", out, "--threads",
               str(a.threads)]
        with open(os.path.join(a.outdir, "reference_uchime.log"), "w") as log:
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if p.returncode != 0:
            sys.exit(f"FATAL: vsearch --uchime_ref exited {p.returncode}")
    ref = {}
    with open(out) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 18:
                sys.exit(f"FATAL: a reference-mode row has {len(fields)} fields, not 18")
            label = fields[1].split(";")[0]
            if label in ref:
                sys.exit(f"FATAL: {label} has two reference-mode rows")
            ref[label] = fields[17]
    if set(ref) != set(seq_of) | {r[0] for r in refctl}:
        sys.exit("FATAL: the reference-mode verdicts do not cover exactly the queries and controls")
    ctrl_y = sum(1 for r in refctl if ref[r[0]] == "Y")
    if ctrl_y == 0:
        sys.exit("FATAL: reference mode called none of its positive controls chimeric")
    for r in refctl:
        control_rows.append((r[0], "reference mode", "two-parent exact chimera",
                             f"{r[2]} x {r[3]} at {r[4]}", ref[r[0]], ""))
    with open(os.path.join(a.outdir, "controls.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["control", "check", "kind", "expected_or_parents", "observed", "result"])
        w.writerows(control_rows)

    # Parents of each in-family query the screen calls chimeric, from the per-sample UCHIME output.
    fam_set = set(fam)
    by_vid = {vid(seq_of[f]): f for f in fam}
    psd = os.path.join(a.results, "chimera", "per_sample")
    pairs = collections.defaultdict(collections.Counter)
    for fn in sorted(os.listdir(psd)):
        if not fn.endswith(".uchime.tsv"):
            continue
        with open(os.path.join(psd, fn)) as fh:
            for line in fh:
                p_ = line.rstrip("\n").split("\t")
                if len(p_) != 18:
                    sys.exit(f"FATAL: {fn} has a row of {len(p_)} fields")
                if p_[17] != "Y":
                    continue
                q = by_vid.get(p_[1].split(";")[0])
                if q is None or calls[q]["call"] != "chimeric":
                    continue
                parents = []
                for lab in (p_[2].split(";")[0], p_[3].split(";")[0]):
                    pf = by_vid.get(lab)
                    if pf not in fam_set:
                        parents.append("(outside the family)")
                    elif genus(pf) in ("", "NA"):
                        parents.append("(no genus)")
                    else:
                        parents.append(genus(pf))
                pairs[q][tuple(sorted(parents))] += 1
    chim_fam = sorted(f for f in fam if calls[f]["call"] == "chimeric")
    missing = [f for f in chim_fam if not pairs[f]]
    if missing:
        sys.exit(f"FATAL: {len(missing)} in-family chimeric queries have no chimeric model in per_sample")
    top = {f: sorted(pairs[f].items(), key=lambda kv: (-kv[1], kv[0]))[0][0] for f in chim_fam}
    inside = lambda pr: sum(1 for g in pr if g != "(outside the family)")
    with open(os.path.join(a.outdir, "parents.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["feature", "chimeric_models", "parent_a", "parent_b", "parents_inside_family"])
        for f in chim_fam:
            w.writerow([f, sum(pairs[f].values()), top[f][0], top[f][1], inside(top[f])])
    genus_parents = collections.Counter(g for f in chim_fam for g in top[f] if g != "(outside the family)")
    top_genera = [g for g, _ in sorted(genus_parents.items(), key=lambda kv: (-kv[1], kv[0]))[:3]]

    # Tables and summary.
    cnt = collections.Counter
    S = {}
    rows = [["Reference-mode UCHIME against SILVA, by the screen's call", "Variants", "Called chimeric",
             "Not chimeric", "Borderline"]]
    for label, sel, key in (("In-family variants the screen calls chimeric", lambda f: calls[f]["call"] == "chimeric", "infamily_chimeric"),
                            ("In-family variants the screen passes", lambda f: calls[f]["call"] != "chimeric", "infamily_passed"),
                            ("Empty sets the screen calls chimeric", lambda f: s2[f] == "not_assigned" and calls[f]["call"] == "chimeric", "empty_chimeric"),
                            ("Empty sets the screen passes", lambda f: s2[f] == "not_assigned" and calls[f]["call"] != "chimeric", "empty_passed")):
        g = [f for f in fam if sel(f)]
        c = cnt(ref[f] for f in g)
        rows.append([label, len(g), c["Y"], c["N"], c["?"]])
        S.update({key: len(g), f"{key}_refY": c["Y"], f"{key}_refN": c["N"], f"{key}_refB": c["?"]})
    rows += [[], ["Empty sets, by the abundance skew at which the screen calls them chimeric", "Variants",
                  "Called chimeric", "Not chimeric", "Borderline"]]
    empty = [f for f in fam if s2[f] == "not_assigned"]
    for label, k2, k16, key in (("At abundance skew 2 and 16", "chimeric", "chimeric", "skew_both"),
                                ("At abundance skew 2 only", "chimeric", "not_chimeric", "skew2_only"),
                                ("At abundance skew 16 only", "not_chimeric", "chimeric", "skew16_only"),
                                ("At neither", "not_chimeric", "not_chimeric", "skew_neither")):
        g = [f for f in empty if skew2[f] == k2 and skew16[f] == k16]
        c = cnt(ref[f] for f in g)
        rows.append([label, len(g), c["Y"], c["N"], c["?"]])
        S.update({key: len(g), f"{key}_refY": c["Y"], f"{key}_refN": c["N"], f"{key}_refB": c["?"]})
    rows += [[], ["Occurrence in a SILVA record, by the step 2 result", "Variants", "Found verbatim",
                  "Of those, called chimeric by the screen", ""]]
    for label, cat, key in (("Single species", "assigned", "exact_single"),
                            ("Bounded set", "ambiguous", "exact_bounded"),
                            ("Empty set", "not_assigned", "exact_empty")):
        g = [f for f in fam if s2[f] == cat]
        ex = [f for f in g if f in exact]
        rows.append([label, len(g), len(ex), sum(1 for f in ex if calls[f]["call"] == "chimeric"), ""])
        S.update({f"{key}_variants": len(g), key: len(ex),
                  f"{key}_chimeric": sum(1 for f in ex if calls[f]["call"] == "chimeric")})
    S["exact_infamily"] = sum(1 for f in fam if f in exact)
    S["exact_infamily_chimeric"] = sum(1 for f in fam if f in exact and calls[f]["call"] == "chimeric")
    rows += [[], ["Controls", "Run", "As expected", "", ""],
             ["Exact occurrence: SILVA fragments unmodified, with one substitution, shuffled and "
              "reverse-complemented, against a brute-force search", len(ctrl), len(ctrl) - bad, "", ""],
             ["Reference mode: exact two-parent chimeras of variants found verbatim in SILVA, called "
              "chimeric", len(refctl), ctrl_y, "", ""]]
    S.update({"exact_controls": len(ctrl), "exact_controls_agree": len(ctrl) - bad,
              "reference_controls": len(refctl), "reference_controls_called": ctrl_y,
              "silva_records": len(records), "queries": len(queries), "in_family": len(fam),
              "parents_two_inside": sum(1 for f in chim_fam if inside(top[f]) == 2),
              "parents_one_inside": sum(1 for f in chim_fam if inside(top[f]) == 1),
              "parents_none_inside": sum(1 for f in chim_fam if inside(top[f]) == 0)})
    with open(os.path.join(a.outdir, "crosscheck_table.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerows(rows)
    with open(os.path.join(a.outdir, "crosscheck_summary.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["quantity", "value"])
        for k in sorted(S):
            w.writerow([k, S[k]])
        w.writerow(["parents_top_genera", "|".join(top_genera)])
    ver = subprocess.run([a.vsearch, "--version"], capture_output=True, text=True)
    with open(os.path.join(a.outdir, "crosscheck.provenance.tsv"), "w", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        for k, v in (("vsearch", (ver.stdout + ver.stderr).strip().split("\n")[0]),
                     ("reference_command", "vsearch --uchime_ref <queries and controls> --db <SILVA records> "
                                           f"--uchimeout reference_uchime.tsv --threads {a.threads}"),
                     ("silva", a.silva), ("silva_sha256", sha256(a.silva)), ("silva_md5", md5(a.silva)),
                     ("queries", a.queries), ("queries_sha256", sha256(a.queries)),
                     ("vsearch_tests", a.vsearch_tests), ("vsearch_tests_sha256", sha256(a.vsearch_tests)),
                     ("results", a.results), ("seed", SEED), ("anchor_nt", ANCHOR),
                     ("min_segment_diffs", MIN_SEGMENT_DIFFS),
                     ("exact_control_records", N_EXACT_CONTROL_RECORDS),
                     ("reference_controls_drawn", N_REFERENCE_CONTROLS)):
            w.writerow([k, v])
    print(f"exact: {S['exact_infamily']} in-family queries found verbatim, "
          f"{S['exact_infamily_chimeric']} of them called chimeric; controls {len(ctrl) - bad}/{len(ctrl)} agree")
    print(f"reference mode: {S['infamily_chimeric_refY']} of {S['infamily_chimeric']} screen calls called Y; "
          f"{S['infamily_passed_refY']} of {S['infamily_passed']} passed variants called Y; "
          f"controls {ctrl_y}/{len(refctl)}")
    print(f"parents: {S['parents_two_inside']} two inside the family, {S['parents_one_inside']} one, "
          f"{S['parents_none_inside']} none; most frequent genera {', '.join(top_genera)}")


if __name__ == "__main__":
    main()
