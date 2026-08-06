#!/usr/bin/env python
"""Step 3: the artefact cascade over variants that returned an empty compatible set.

    python cascade.py <empty_set_fasta> <ref_fasta> <rrn_fasta> <conspecific_fasta> <out_dir>

An empty compatible set means no described species carrying a record survives rule-out. That is a
necessary condition for novelty and nowhere near a sufficient one, because four ordinary things
produce the same result. This removes them, in the order a cheaper test should precede a more
expensive one.

  1. CHIMERIC and 2. BORDERLINE. A variant assembled from two real parents belongs to neither, so
     it is compatible with neither. `vsearch --uchime_ref` against the type-strain reference, whose
     three-way verdict (Y / N / ?) supplies both classes directly.
  3. FURTHER rrn COPY. The reference deposits one 16S copy per type strain. A genome with several
     operons carries copies the reference does not hold, differing by up to 172 mismatches in this
     family, so a query matching one of those is an ordinary member of a described species.
  4. Non-type conspecific. A sequence from a non-type strain of a described species is likewise
     absent from a type-anchored reference by construction.

THRESHOLD, and where it comes from. The two reference searches call a match at 98.65%
identity, the 16S species boundary of Kim et al. 2014, which is the quantity those searches are
actually asking about, which is whether this variant is the same species as a sequence already known. It is not
unassigner's 0.975 min_id, which feeds a beta-binomial model rather than answering an
identity question, and carrying that value here would import a calibration it does not have. The
choice is swept at 97.0 and 99.0 so its influence is visible rather than asserted.

Both reference searches run exhaustive (`--maxaccepts 0 --maxrejects 0`). Under vsearch's defaults a
reference the search never reached returns the same verdict as a reference holding no match, and the
verdict here is the absence of a match, so a truncated search would manufacture survivors.

What survives is a CANDIDATE. Confirmation needs genome data under the minimal standards for the use
of genome sequences in prokaryote taxonomy; nothing here decides novelty.
"""
import argparse
import collections
import os
import subprocess
import sys

SPECIES_BOUNDARY = 0.9865      # Kim et al. 2014
SWEEP = (0.970, 0.9865, 0.990)


def read_ids(fasta):
    return [ln[1:].split()[0] for ln in open(fasta) if ln.startswith(">")]


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:                      # never assume a subprocess succeeded
        sys.exit(f"FATAL: {cmd[0]} exited {r.returncode}\n{' '.join(cmd)}\n{r.stderr[-2000:]}")
    return r


def uchime(query, ref, out_dir):
    """Three-way chimera verdict from vsearch --uchime_ref."""
    ch = os.path.join(out_dir, "uchime_chimeras.fasta")
    no = os.path.join(out_dir, "uchime_nonchimeras.fasta")
    bd = os.path.join(out_dir, "uchime_borderline.fasta")
    run(["vsearch", "--uchime_ref", query, "--db", ref,
         "--chimeras", ch, "--nonchimeras", no, "--borderline", bd])
    return set(read_ids(ch)), set(read_ids(bd))


def best_identity(query, db, out_dir, tag):
    """Exhaustive search; best fractional identity per query, or absent if nothing hit."""
    out = os.path.join(out_dir, f"{tag}_hits.tsv")
    run(["vsearch", "--usearch_global", query, "--db", db, "--id", "0.90", "--iddef", "2",
         "--maxaccepts", "0", "--maxrejects", "0", "--userout", out,
         "--userfields", "query+target+id2"])
    best = {}
    with open(out) as fh:
        for ln in fh:
            q, t, i = ln.rstrip("\n").split("\t")
            v = float(i) / 100.0
            if q not in best or v > best[q][0]:
                best[q] = (v, t)
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("empty_fasta")
    p.add_argument("ref_fasta")
    p.add_argument("rrn_fasta")
    p.add_argument("conspecific_fasta")
    p.add_argument("out_dir")
    p.add_argument("--fallback_fasta",
                   help="Per-region inserts for the species with no admissible full-length "
                        "record. Survivors matching one at the rule-out threshold are recovered "
                        "as that species and marked as resting on a primer-flanked insert, "
                        "following the companion study's stage 3. Without this screen a variant belonging "
                        "to one of those species is miscounted as a candidate.")
    p.add_argument("--fallback_threshold", type=float, default=0.975,
                   help="unassigner's hard-default min_id, which is the threshold the companion study "
                        "specifies for this screen. Distinct from the 0.9865 species boundary "
                        "used by the artefact searches, which answer a different question.")
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    qids = read_ids(args.empty_fasta)
    print(f"empty-set variants entering the cascade: {len(qids)}")
    if not qids:
        sys.exit("nothing to screen")

    chim, border = uchime(args.empty_fasta, args.ref_fasta, args.out_dir)
    print(f"  chimeric  : {len(chim)}")
    print(f"  borderline: {len(border)}")

    rrn = best_identity(args.empty_fasta, args.rrn_fasta, args.out_dir, "rrn")
    con = best_identity(args.empty_fasta, args.conspecific_fasta, args.out_dir, "conspecific")
    print(f"  with any rrn-copy hit above 90%   : {len(rrn)}")
    print(f"  with any conspecific hit above 90%: {len(con)}")

    print(f"\n=== cascade at the {SPECIES_BOUNDARY:.4f} species boundary (Kim et al. 2014) ===")
    verdicts = {}
    counts = collections.Counter()
    for q in sorted(qids):                                       # sorted
        if q in chim:
            v = "chimeric"
        elif q in border:
            v = "borderline_chimeric"
        elif rrn.get(q, (0,))[0] >= SPECIES_BOUNDARY:
            v = "further_rrn_copy"
        elif con.get(q, (0,))[0] >= SPECIES_BOUNDARY:
            v = "non_type_conspecific"
        else:
            v = "candidate"
        verdicts[q] = v
        counts[v] += 1

    # The fallback screen, applied only to what survived the four artefact filters. Seven species have no
    # admissible full-length record, so a variant belonging to one of them is compatible with
    # nothing and reaches this point looking novel. Recovering it here is the difference between
    # a candidate and a species the reference simply could not represent at full length.
    fb = {}
    if args.fallback_fasta:
        survivors = [q for q in qids if verdicts[q] == "candidate"]
        if survivors:
            surv_fa = os.path.join(args.out_dir, "cascade_survivors.fasta")
            keep = False
            with open(args.empty_fasta) as fh, open(surv_fa, "w", newline="\n") as out:
                sset = set(survivors)
                for ln in fh:
                    if ln.startswith(">"):
                        keep = ln[1:].split()[0] in sset
                    if keep:
                        out.write(ln)
            fb = best_identity(surv_fa, args.fallback_fasta, args.out_dir, "fallback")
            rec = 0
            for q in survivors:
                if fb.get(q, (0,))[0] >= args.fallback_threshold:
                    verdicts[q] = "recovered_on_fallback_insert"
                    counts["candidate"] -= 1
                    counts["recovered_on_fallback_insert"] += 1
                    rec += 1
            print(f"\nfallback screen at {args.fallback_threshold:.4f}: "
                  f"{rec} of {len(survivors)} survivors recovered")
        else:
            print("\nfallback screen: no survivors to screen")
    else:
        print("\nfallback screen: NOT RUN (no --fallback_fasta given). Any variant belonging to "
              "one of the seven species without a full-length record is counted as a candidate.")

    for k in ("chimeric", "borderline_chimeric", "further_rrn_copy",
              "non_type_conspecific", "recovered_on_fallback_insert", "candidate"):
        print(f"  {k:22s} {counts[k]:7d}  {100*counts[k]/len(qids):6.2f}%")
    assert sum(counts.values()) == len(qids), "cascade classes do not sum to the input"

    print("\n=== threshold sweep: candidates surviving at each cutoff ===")
    for thr in SWEEP:
        n = sum(1 for q in qids
                if q not in chim and q not in border
                and rrn.get(q, (0,))[0] < thr and con.get(q, (0,))[0] < thr)
        print(f"  identity {thr:.4f} -> {n} candidates ({100*n/len(qids):.2f}%)")

    out = os.path.join(args.out_dir, "cascade_verdicts.tsv")
    with open(out, "w", newline="\n") as fh:
        fh.write("query_id\tverdict\tbest_rrn_identity\tbest_rrn_target\t"
                 "best_conspecific_identity\tbest_conspecific_target\t"
                 "best_fallback_identity\tbest_fallback_target\n")
        for q in sorted(qids):
            ri, rt = rrn.get(q, ("", ""))
            ci, ct = con.get(q, ("", ""))
            ri = f"{ri:.4f}" if ri != "" else ""
            ci = f"{ci:.4f}" if ci != "" else ""
            fi, ft = fb.get(q, ("", ""))
            fi = f"{fi:.4f}" if fi != "" else ""
            fh.write(f"{q}\t{verdicts[q]}\t{ri}\t{rt}\t{ci}\t{ct}\t{fi}\t{ft}\n")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
