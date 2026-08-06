#!/usr/bin/env python
"""Classify wrapper around Unassigner (Tanes 2024).

Runs `unassign` on the 460-species Lactobacillaceae type-strain reference and turns its
per-(query, type-strain) rule-out probabilities into a compatible set per query.

Decision rule, from Tanes 2024 main text p.5. A species is compatible, meaning not ruled out, when
its rule-out probability is below 0.5, and ruled out at 0.5 or above. Unassigner emits the
probabilities and stops, the 0.5 cutoff living in Tanes 2024's main text and code rather than the
supplement, so this wrapper applies it. The call per query:
    not_assigned   |compatible| == 0   (an empty set, which is the conservative novelty
                                        signal rather than proof of novelty)
    assigned       |compatible| == 1
    ambiguous      |compatible| >= 2    (16S cannot separate these species)

This wrapper runs the pinned tool (unassigner 1.1.1) and reads its output. It reimplements none of
the algorithm.

--threshold is not passed. unassign's own min_id default, 0.975 hard and 0.991 soft from Tanes
2024 p.5, is the method. 0.9865 is neither a tool default nor a calibration made here. Kim 2014
p.350 conditions that value on complete sequences and excludes NGS community
data, and the F-score derivation on this family peaks at F1=0.7312 (Kim's domain-wide figure is
0.953) on a plateau, so no 16S threshold demarcates species here and there is nothing to choose.
min_id and the 0.5 rule-out cutoff are different quantities. min_id feeds the model, acting in soft
mode as a half-maximum rather than a boundary, and 0.5 decides the output.

The reference is injected with --type_strain_fasta, which is the only path-based way to use a
custom reference in 1.1.1. --db_dir names a managed cache. command.py:106-107 calls
download_type_strain_data() unconditionally and process_ltp_seqs() rewrites
unassigner_species.fasta there, which overwrites the reference with 0 bytes.
The publisher's LTP URL is also dead, returning 301 then HTML, which parses to 0 sequences and
writes an empty reference without raising.
"""
import argparse
import collections
import os
import shutil
import subprocess
import sys

import paths
from species_rank import species_rank

DEFAULT_REF = os.path.join(paths.CLASSIFIER_OUT, "db", "unassigner_species.fasta")
RULE_OUT_CUTOFF = 0.5  # Tanes 2024 p.5

CompatResult = collections.namedtuple(
    "CompatResult", ["query_id", "call", "n_compatible", "compatible", "best"])


def _one_unassign(query_fasta, output_dir, reference, threshold, soft, num_cpus,
                  ref_mismatch_positions):
    """One `unassign` invocation into output_dir; returns its unassigner_output.tsv path."""
    os.makedirs(output_dir, exist_ok=True)
    # unassigner's command.py reuses a cached unassigner_query_hits.txt if present
    # (FileAligner path). A partial/stale copy left by an interrupted prior run would be
    # parsed as garbage and crash; always start each classification from a fresh alignment.
    stale = os.path.join(output_dir, "unassigner_query_hits.txt")
    if os.path.exists(stale):
        os.remove(stale)
    cmd = ["unassign", os.path.abspath(query_fasta),
           "--type_strain_fasta", os.path.abspath(reference),
           "--output_dir", os.path.abspath(output_dir),
           ]
    # --threshold is passed only where a caller explicitly asks for one, so "not passed" is
    # representable and a default cannot flow through unnoticed.
    #
    # Passing nothing lets unassign use its own documented default, min_id 0.975 (hard) or 0.991
    # (soft), Tanes 2024 p.5. That is the method. tau=0.9865 is neither a tool default nor a
    # calibration made here, and the F-score derivation on this family peaks at F1=0.7312 on a
    # plateau (Kim's domain-wide figure is 0.953), so no 16S threshold demarcates species here.
    if threshold is not None:
        cmd += ["--threshold", str(threshold)]
    if soft:
        cmd.append("--soft_threshold")
    if num_cpus:
        cmd += ["--num_cpus", str(num_cpus)]
    if ref_mismatch_positions:
        cmd += ["--ref_mismatch_positions", os.path.abspath(ref_mismatch_positions)]
    # stderr carries the (harmless, pinned) --type_strain_fasta deprecation notice.
    return cmd, os.path.join(output_dir, "unassigner_output.tsv")


def _split_fasta(query_fasta, k, out_dir):
    """Round-robin the query records into k chunk FASTAs; return (paths, n_records)."""
    records, hdr, seq = [], None, []
    with open(query_fasta) as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    records.append(hdr + "".join(seq))
                hdr, seq = line, []
            else:
                seq.append(line)
    if hdr is not None:
        records.append(hdr + "".join(seq))
    k = max(1, min(k, len(records)))
    paths = [os.path.join(out_dir, f"chunk_{i}.fasta") for i in range(k)]
    handles = [open(p, "w") for p in paths]
    for i, rec in enumerate(records):
        handles[i % k].write(rec)
    for h in handles:
        h.close()
    return paths, len(records)


def run_unassign(query_fasta, output_dir, reference=DEFAULT_REF, threshold=None,
                 soft=False, num_cpus=None, ref_mismatch_positions=None, jobs=1):
    """Invoke the pinned `unassign` CLI; return the path to unassigner_output.tsv.

    ref_mismatch_positions: per-type-strain conspecific mismatch-position file (build_mismatch_db.py);
    given -> VARIABLE-rate algorithm (task 15), None -> constant-rate (gamma=0).
    jobs>1: split the query set into `jobs` chunks and run that many `unassign` processes
    concurrently, then concatenate their outputs. The alignment+beta-binomial is single-threaded per
    process and queries are independent, so chunk-then-merge is identical to a serial run; each chunk
    writes its own output dir (no shared state). The reference .udb is pre-built once to avoid a
    concurrent-build race."""
    os.makedirs(output_dir, exist_ok=True)
    if not jobs or jobs <= 1:
        cmd, tsv = _one_unassign(query_fasta, output_dir, reference, threshold, soft, num_cpus,
                                 ref_mismatch_positions)
        subprocess.run(cmd, check=True, stderr=subprocess.DEVNULL)
        return tsv

    # pre-build the reference udb once (else N processes race to build it and corrupt it)
    udb = os.path.splitext(os.path.abspath(reference))[0] + ".udb"
    if not os.path.exists(udb):
        subprocess.run(["vsearch", "--makeudb_usearch", os.path.abspath(reference), "--output", udb],
                       check=True, stderr=subprocess.DEVNULL)
    chunk_dir = os.path.join(output_dir, "_chunks")
    os.makedirs(chunk_dir, exist_ok=True)
    chunks, _ = _split_fasta(query_fasta, jobs, chunk_dir)
    procs, tsvs = [], []
    for i, chunk in enumerate(chunks):
        cdir = os.path.join(chunk_dir, f"out_{i}")
        cmd, tsv = _one_unassign(chunk, cdir, reference, threshold, soft, 1, ref_mismatch_positions)
        procs.append(subprocess.Popen(cmd, stderr=subprocess.DEVNULL))
        tsvs.append(tsv)
    failed = [i for i, p in enumerate(procs) if p.wait() != 0]
    if failed:
        raise subprocess.CalledProcessError(1, f"unassign chunk(s) {failed}")
    merged = os.path.join(output_dir, "unassigner_output.tsv")
    with open(merged, "w") as out:
        for i, tsv in enumerate(tsvs):
            with open(tsv) as inp:
                header = inp.readline()
                if i == 0:
                    out.write(header)
                for line in inp:
                    out.write(line)
    # Merge algorithm_output.tsv too (the raw per-candidate rows carrying mu2 and
    # nonregion_positions_in_subject). unassigner_output.tsv does not carry these, and genus_layer's
    # full-length projection reads them; a chunked run must not silently drop a file a downstream step
    # needs (that is how the D1 genus pass crashed, 2026-07-19).
    algo = os.path.join(output_dir, "algorithm_output.tsv")
    algo_chunks = [os.path.join(os.path.dirname(t), "algorithm_output.tsv") for t in tsvs]
    if all(os.path.exists(a) for a in algo_chunks):
        with open(algo, "w") as out:
            for i, a in enumerate(algo_chunks):
                with open(a) as inp:
                    header = inp.readline()
                    if i == 0:
                        out.write(header)
                    for line in inp:
                        out.write(line)
    shutil.rmtree(chunk_dir, ignore_errors=True)   # merged outputs are the only artifacts we keep
    return merged


def parse_output(tsv_fp):
    """Group unassigner_output.tsv rows by query; return {query_id: [(species, prob)]}.
    Rows with species 'NA' or probability 'NA' (no >=90% alignment) contribute nothing."""
    by_query = collections.defaultdict(list)
    seen = []  # preserve query order of first appearance
    with open(tsv_fp) as f:
        header = f.readline().rstrip("\n").split("\t")
        qi = header.index("query_id")
        si = header.index("species")
        pi = header.index("probability_incompatible")
        for line in f:
            v = line.rstrip("\n").split("\t")
            q, sp, prob = v[qi], v[si], v[pi]
            if q not in by_query:
                seen.append(q)
            if sp == "NA" or prob == "NA":
                by_query[q]  # touch so the query is registered (empty)
                continue
            by_query[q].append((sp, float(prob)))
    return seen, by_query


def compatible_sets(seen, by_query, cutoff=RULE_OUT_CUTOFF):
    """Apply the rule-out<cutoff rule -> a CompatResult per query.

    The compatible set is counted at species rank: 16S resolves species, not subspecies, so two
    subspecies of one species are one compatible species, and a read compatible only with them is
    'assigned', not 'ambiguous' (- e.g. L. delbrueckii's 6 subspecies, reuteri's
    9). Every name is folded to its binomial here (autonyms included); reporting a subspecies would
    imply a resolution 16S does not have. Genuinely distinct species that share 16S (e.g. Dellaglioa
    algida/carnosa) keep their separate binomials and remain ambiguous, as they should.
    """
    results = []
    for q in seen:
        rows = by_query.get(q, [])
        compat = sorted([(species_rank(sp), p) for sp, p in rows if p < cutoff], key=lambda x: x[1])
        # already sorted by ascending rule-out, so the first row per species is its best representative
        best = compat[0] if compat else None
        uniq = []
        names = set()
        for sp, p in compat:
            if sp not in names:
                names.add(sp)
                uniq.append((sp, p))
        n = len(uniq)
        call = "not_assigned" if n == 0 else ("assigned" if n == 1 else "ambiguous")
        results.append(CompatResult(q, call, n, uniq, best))
    return results


def classify(query_fasta, output_dir, reference=DEFAULT_REF, threshold=None,
             soft=False, num_cpus=None, cutoff=RULE_OUT_CUTOFF, ref_mismatch_positions=None, jobs=1):
    tsv = run_unassign(query_fasta, output_dir, reference, threshold, soft, num_cpus,
                       ref_mismatch_positions=ref_mismatch_positions, jobs=jobs)
    seen, by_query = parse_output(tsv)
    return compatible_sets(seen, by_query, cutoff)


def write_summary(results, out_fp):
    with open(out_fp, "w") as f:
        f.write("query_id\tcall\tn_compatible\tcompatible_species\tbest_species\tbest_prob\n")
        for r in results:
            species = "|".join(sp for sp, _ in r.compatible)
            bs, bp = (r.best[0], f"{r.best[1]:.4g}") if r.best else ("", "")
            f.write(f"{r.query_id}\t{r.call}\t{r.n_compatible}\t{species}\t{bs}\t{bp}\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("query_fasta")
    p.add_argument("--reference", default=DEFAULT_REF)
    p.add_argument("--output_dir", required=True)
    p.add_argument("--threshold", type=float, default=None,
                   help="Override unassign's own min_id default. Not passed unless given: "
                        "the tool's documented default (0.975 hard / 0.991 soft, Tanes 2024 "
                        "p.5) is the method. 0.9865 has no recorded origin.")
    p.add_argument("--soft_threshold", action="store_true")
    p.add_argument("--num_cpus", type=int)
    p.add_argument("--ref_mismatch_positions",
                   help="variable-rate DB (build_mismatch_db.py); omit for constant-rate")
    p.add_argument("--jobs", type=int, default=1,
                   help="split queries into N concurrent unassign processes (identical result, ~Nx faster)")
    p.add_argument("--summary")
    args = p.parse_args()
    results = classify(args.query_fasta, args.output_dir, args.reference,
                       args.threshold, args.soft_threshold, args.num_cpus,
                       ref_mismatch_positions=args.ref_mismatch_positions, jobs=args.jobs)
    if args.summary:
        write_summary(results, args.summary)
    calls = collections.Counter(r.call for r in results)
    print(f"queries: {len(results)}  calls: {dict(calls)}", file=sys.stderr)
    for r in results[:20]:
        print(f"{r.query_id}\t{r.call}\t{r.n_compatible}\t"
              f"{'|'.join(sp for sp,_ in r.compatible)}")


if __name__ == "__main__":
    main()
