#!/usr/bin/env python
"""Build the variable-rate mismatch-position database for Unassigner (task 15).

Unassigner's variable-mismatch-rate algorithm (Tanes 2024 supplement, s0003 lines 18-24) needs
a training file of per-type-strain conspecific mismatch positions, supplied via
`unassign --ref_mismatch_positions`. Without it the correction term gamma=0 (mu2=mu1) and the
algorithm degrades to constant-rate. This script builds that file.

Provenance:
  [QUOTE, Tanes s0003 l.22] count_mismatches records, for each type-strain sequence, the
    coordinates in the type strain sequence that mismatch a closely-related full-length 16S.
    -> so the type-strain FASTA fed here is the same file unassign uses as its reference
       (outputs/classifier/db/unassigner_species.fasta); positions live in the type-strain frame
       and are looked up by unassign via region.in_subject() (same frame). Verified byte-identity.
  [OURS] Tanes trains on Green Genes "closely related sequences" (the 97% clustering threshold). We instead use
    the ANI>=95 in-family conspecific collection (family_conspecifics.fasta, genome-truth
    conspecificity, Kim 2014) and RESTRICT to same-species (type strain, conspecific) pairs by
    exact species membership -- because in Lactobacillaceae 16S >=97% spans many species (the
    collapse groups), so an unfiltered run would pollute each species' rate with heterospecifics.
    This is the per-species conspecific 16S training design. Species with no conspecific -> no rows
    -> gamma=0 -> constant-rate fallback for that species (by design).

The variable-rate estimator this file feeds is not scored. unified_score.py reads constant-rate cells
only, and pipeline/stage2_ruleout.sh passes no --ref_mismatch_positions, so no reported number
and no deposited artefact depends on this file.

Two builds of count_mismatches produce two different files here, and the tool version alone does
not separate them. The ref_mismatch_positions.tsv on disk was built under
patches/unassigner_lactotypedb.patch, whose find_mismathes re-aligns a hit with parasail when
vsearch's rows are unequal in length or when the row-derived position count runs past the
reported mismatch count. Stock count_mismatches frame-shifts every indel-carrying pair and
reports hundreds of phantom positions.

build_env.sh installs patches/unassigner_1.1.1_installed.patch. Its mismatch_db.py hunks add
_realign_hit and the id-keyed sequence lookups, and find_mismathes does not call them, so a
current install reads vsearch's rows directly. Re-running this script against such an install
produces a different file from the one on disk. Restoring the re-alignment would move
mismatch_db.py's sha256 and every value recorded for it in workflow/env/tool_bytes.tsv, which is
why the installed build is left as it stands and the limitation is recorded here instead.
"""
import argparse
import collections
import os
import subprocess

import paths

TS_DEFAULT = os.path.join(paths.CLASSIFIER_OUT, "db", "unassigner_species.fasta")
CONSP_DEFAULT = os.path.join(paths.CLASSIFIER_OUT, "validation", "family_conspecifics.fasta")


def id_species(fp):
    """{seqid: species} from '>seqid<whitespace>species' (seqid = first whitespace token)."""
    m = {}
    for line in open(fp):
        if line.startswith(">"):
            h = line[1:].rstrip("\n")
            parts = h.split(None, 1)
            m[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
    return m


def seq_lengths(fp):
    lens, name, n = {}, None, 0
    for line in open(fp):
        if line.startswith(">"):
            if name is not None:
                lens[name] = n
            name = line[1:].rstrip("\n").split(None, 1)[0]
            n = 0
        else:
            n += len(line.strip())
    if name is not None:
        lens[name] = n
    return lens


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--typestrains", default=TS_DEFAULT,
                    help="reference type-strain FASTA (must match unassign's reference)")
    ap.add_argument("--conspecifics", default=CONSP_DEFAULT)
    ap.add_argument("--raw", default=os.path.join(paths.CLASSIFIER_OUT, "mismatch_db",
                                                  "raw_mismatch_positions.tsv"))
    ap.add_argument("--out", default=os.path.join(paths.CLASSIFIER_OUT, "db",
                                                  "ref_mismatch_positions.tsv"))
    ap.add_argument("--num_cpus", type=int, default=8)
    ap.add_argument("--reuse_raw", action="store_true",
                    help="skip count_mismatches if the raw file already exists")
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.raw), exist_ok=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    ts_sp = id_species(args.typestrains)         # GCF_x -> species
    cn_sp = id_species(args.conspecifics)        # lcl|... -> species
    ts_len = seq_lengths(args.typestrains)

    # Exact membership, not prefix. Every conspecific species must be a reference species,
    # else the same-species join below is silently wrong.
    missing = set(cn_sp.values()) - set(ts_sp.values())
    assert not missing, f"conspecific species absent from the reference roster: {sorted(missing)[:10]}"
    print(f"reference type strains: {len(ts_sp)} | conspecific seqs: {len(cn_sp)} "
          f"across {len(set(cn_sp.values()))} species (all in reference roster)")

    # 1. patched count_mismatches: type strains (query) vs conspecifics (reference), >=97% id.
    if not (args.reuse_raw and os.path.exists(args.raw)):
        cmd = ["count_mismatches", args.typestrains, args.conspecifics, args.raw]
        if args.num_cpus:
            cmd += ["--num-cpus", str(args.num_cpus)]
        print(f"[count_mismatches] {' '.join(cmd)}", flush=True)
        subprocess.run(cmd, check=True)
    raw_lines = kept = drop_cross = drop_unknown = bad_pos = zero_pos = 0
    per_ts = collections.Counter()
    max_pos_seen = 0

    # 2. same-species exact-membership post-filter -> the DB unassign consumes.
    with open(args.raw) as fin, open(args.out, "w") as fout:
        for line in fin:
            line = line.rstrip()                 # strips trailing tab of 0-mismatch lines (as load_database does)
            if not line:
                continue
            raw_lines += 1
            t = line.split("\t")
            ts_id, cn_id = t[0], t[1]
            if ts_id not in ts_sp or cn_id not in cn_sp:
                drop_unknown += 1
                continue
            if ts_sp[ts_id] != cn_sp[cn_id]:
                drop_cross += 1
                continue
            positions = [int(x) for x in t[2:]]
            if not positions:
                zero_pos += 1
            else:
                lo, hi = min(positions), max(positions)
                max_pos_seen = max(max_pos_seen, hi)
                if lo < 1 or hi > ts_len.get(ts_id, 0):
                    bad_pos += 1                 # a position outside the type strain -> a bug, surface it
            fout.write(line + "\n")
            kept += 1
            per_ts[ts_id] += 1

    counts = sorted(per_ts.values())
    covered = len(per_ts)
    print(f"\nraw pairs: {raw_lines}")
    print(f"  dropped cross-species: {drop_cross} | dropped unknown-id: {drop_unknown}")
    print(f"  KEPT same-species pairs: {kept}")
    print(f"  type strains with >=1 conspecific (variable-rate active): {covered}/{len(ts_sp)} "
          f"(the other {len(ts_sp)-covered} -> gamma=0 constant-rate fallback)")
    if counts:
        print(f"  conspecifics per covered type strain: min={counts[0]} "
              f"median={counts[len(counts)//2]} max={counts[-1]}")
    print(f"  0-position (identical-16S) pairs: {zero_pos}")
    print(f"  max mismatch position: {max_pos_seen} | positions outside type strain [RED>0]: {bad_pos}")
    assert bad_pos == 0, "positions outside the type strain sequence -- coordinate bug"
    assert covered > 0, "no same-species pairs kept -- the join is broken"
    print(f"\nDB written: {args.out}")


if __name__ == "__main__":
    main()
