#!/usr/bin/env python3
"""Sensitivity of the non-type conspecific results to the seeds whose 16S search never ran.

    python workflow/sensitivity_unsearched_seeds.py --workdir <new folder> [--genomes <dir>]
        [--refs-matrix <dir>] [--threads 8] [--ani-jobs 5] [--cells 4]

The stackebrandtcurves campaign takes each seed's query from its own 16S database, which holds only
the copies NCBI's annotation marks complete at both ends with no run of six or more N, so a seed
whose copies all fail that rule is never searched, and the conspecific benchmark holds its species'
sequences only where another seed's search returned them. This script repeats the campaign for those
seeds with a relaxed query, and scores the sequences it admits under the benchmark's scoring rules:

  1. the query of each such seed is its LactoTypeDB record or, for an abstaining type strain, the
     longest 16S rRNA gene copy of its genome's RefSeq annotation in the campaign cache
  2. the query is searched against the campaign's 16S database at 97% identity, where the campaign
     searched at 90% (stackebrandtcurves --min-pctid), to limit the genome comparisons
  3. fastANI compares the seed genome with the genome of each assembly the search returned, with
     the campaign's --minFraction 0.1, and admits an assembly at ANI >= 95 unless the release
     designates it as type material or quarantines it, or the conspecific set already holds it
  4. each admitted assembly is compared with every seed of its genus as well, and takes the closest
     seed and the species within 95% ANI over all of them, by build_conspecifics.py's own rule
  5. its 16S records in the campaign's database of at least 1,200 nt, as build_conspecifics.py takes
     them, are cut to each region by cut_region of src/fallback.py
  6. Unassigner at its hard default, through workflow/one_cell.sh, classifies them against
     LactoTypeDB alone and LTP 08_2023 with LactoTypeDB substituted at full length and every region,
     and against LTP 08_2023 as published at full length
  7. unified_score.py's scorer counts each cell under its rule (within95: a call naming any species
     within 95% ANI of the assembly is resolved) and with the closest seed's species alone (closest)

The control runs the search of step 2 from the LactoTypeDB record of each seed the campaign did
search, and counts the rows of the campaign's output at ANI >= 95 whose assembly it returns.

Writes to outputs/classifier/validation/:
  unsearched_seeds_conspecifics.fasta   the admitted 16S sequences, ">seqid <closest seed's species>"
  unsearched_seeds_conspecifics.tsv     one row per sequence: its assembly, the closest seed and its
                                        ANI, and the species within 95% ANI
  unsearched_seeds_ani_pairs.tsv        every seed and admitted assembly at ANI >= 95, the pairs the
                                        labels of step 4 are taken over
  unsearched_seeds_cells.tsv            per reference, region and rule: the sequences queried and
                                        scored, resolved, misassigned, ambiguous and no call
  unsearched_seeds_roster.tsv           per seed of the clean roster: whether the campaign searched
                                        it, the query of this search, and for a searched seed the
                                        campaign's rows at ANI >= 95 and those whose assembly the
                                        control's search returns
and its working files (queries, search hits, fastANI output, Unassigner cells) to --workdir, which
must not exist. Reads the campaign cache and the Living Tree Project references, which this
repository does not redistribute, and the seed genomes the genome archive holds. It is run by hand.
"""
import argparse
import collections
import concurrent.futures
import csv
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_conspecifics as bc  # noqa: E402  (puts src/ on the path)
import paths  # noqa: E402
import fallback  # noqa: E402
import lib  # noqa: E402
import quarantine  # noqa: E402
import version  # noqa: E402
from species_rank import species_rank  # noqa: E402
from stackebrandtcurves import refseq as campaign_refseq  # noqa: E402  (the campaign's own 16S rule)

CACHE = os.path.join(paths.REFSEQ_CACHE, "refseq_data")
ACCESSIONS = os.path.join(CACHE, "refseq_16S_accessions.txt")
RNA_DIR = os.path.join(CACHE, "rna_fasta")
GENOME_DIR = os.path.join(CACHE, "genome_fasta")
VALIDATION = os.path.join(paths.CLASSIFIER_OUT, "validation")
RELEASE_FASTA = os.path.join(paths.DB_OUTPUT_ROOT, "lactotypedb.fasta")
LTDB_REF = os.path.join(paths.CLASSIFIER_OUT, "db", "unassigner_species.fasta")
BENCHMARK = os.path.join(VALIDATION, "conspecific_benchmark.tsv")
SEARCH_ID = "0.97"      # step 2
MIN_FRACTION = "0.1"    # the campaign's fastANI argument
MIN_16S_LEN = 1200      # build_conspecifics.admissions
ANI_THREADS = "4"
PGAP_16S = "[product=16S ribosomal RNA]"
OUT_FASTA = os.path.join(VALIDATION, "unsearched_seeds_conspecifics.fasta")
OUT_SEQS = os.path.join(VALIDATION, "unsearched_seeds_conspecifics.tsv")
OUT_PAIRS = os.path.join(VALIDATION, "unsearched_seeds_ani_pairs.tsv")
OUT_CELLS = os.path.join(VALIDATION, "unsearched_seeds_cells.tsv")
OUT_ROSTER = os.path.join(VALIDATION, "unsearched_seeds_roster.tsv")
SEQ_FIELDS = ["seqid", "assembly", "closest_seed", "closest_species", "closest_ani", "species_within_95"]
CELL_FIELDS = ["reference", "region", "rule", "queries", "scored", "resolved", "misassigned",
               "ambiguous", "no_call"]
ROSTER_FIELDS = ["seed", "species", "searched_by_the_campaign", "why_not_searched", "query_source",
                 "query_len", "campaign_rows_at_ani95", "returned_by_this_search"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", required=True, help="working folder for the intermediate files; must not exist")
    ap.add_argument("--genomes", default=os.path.join(paths.REPO, lib.GENOME_DIR),
                    help="the staged type genomes, as the genome archive unpacks them (default: data/genomes)")
    ap.add_argument("--refs-matrix", default=os.path.join(paths.CLASSIFIER_OUT, "refs_matrix"),
                    help="the folder workflow/build_ltp_references.py writes the LTP references to")
    ap.add_argument("--threads", type=int, default=8, help="vsearch threads")
    ap.add_argument("--ani-jobs", type=int, default=5, help="fastANI runs at once, each on 4 threads")
    ap.add_argument("--cells", type=int, default=4, help="Unassigner cells at once")
    return ap.parse_args()


def references(a):
    """(reference label of unified_score.py, cell tag, FASTA, levels) per reference scored."""
    sub = os.path.join(a.refs_matrix, "ltp_sub", "unassigner_species.fasta")
    stock = os.path.join(a.refs_matrix, "ltp_stock", "unassigner_species.fasta")
    return [("LactoTypeDB-460", "ltdb", LTDB_REF, None),
            ("LTP_08_2023 (our460-substituted)", "ltp_sub", sub, None),
            ("LTP_08_2023 (stock)", "ltp_stock", stock, ["full_length"])]


def required(a):
    return [
        (bc.REFSEQ_16S, "REFSEQ_CACHE", "the campaign's RefSeq 16S database"),
        (ACCESSIONS, "REFSEQ_CACHE", "the campaign's map of 16S records to assemblies"),
        (RNA_DIR, "REFSEQ_CACHE", "the campaign's RefSeq RNA annotations"),
        (GENOME_DIR, "REFSEQ_CACHE", "the campaign's genome files"),
        (bc.SC_OUT, "REFSEQ_CACHE", "the campaign's ANI output"),
        (bc.SEEDS, None, "the seed roster"),
        (bc.SEEDS_MAP, None, "the release's representative genomes"),
        (bc.TYPE_GENOMES, None, "the release's type genomes"),
        (quarantine.DEFAULT_QUARANTINE_PATH, None, "the release's quarantine list"),
        (RELEASE_FASTA, None, "the release's 16S records"),
        (BENCHMARK, None, "the conspecific benchmark"),
        (os.path.join(paths.CLASSIFIER_OUT, "canonical_label_map.tsv"), None,
         "the label map workflow/build_canonical_species.py writes"),
        (a.genomes, None, "the staged type genomes (--genomes)"),
    ] + [(fa, None, f"the Unassigner reference {tag} (--refs-matrix)") for _l, tag, fa, _v in references(a)]


def why_not_searched(rna_fp):
    """Why the campaign's 16S database holds no copy of a seed, by the campaign's own rule
    (stackebrandtcurves RefSeq.is_16S, at its default of at most five N in a row), applied to the seed's
    RefSeq RNA annotation."""
    if rna_fp is None:
        return "no RefSeq RNA annotation in the campaign cache"
    rule = campaign_refseq.RefSeq()
    copies = [(h, s) for h, s in lib.read_fasta(rna_fp)
              if campaign_refseq.parse_desc(h)[1].get("product") == "16S ribosomal RNA"]
    if not copies:
        return "no 16S rRNA gene copy"
    if not any(campaign_refseq.is_full_length_16S(h) for h, _s in copies):
        return "every 16S copy marked partial"
    if not any(rule.is_16S(h, s) for h, s in copies):
        return "every complete 16S copy carries a run of six or more N"
    return "a 16S copy meets the campaign's rule"


def run_logged(argv, log):
    with open(log, "w") as fh:
        return subprocess.run(argv, stdout=fh, stderr=subprocess.STDOUT).returncode


def run_all(jobs, n):
    """Run each (label, argv, log) with at most n at once, and stop where any exits non-zero."""
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        futs = {ex.submit(run_logged, argv, log): (label, log) for label, argv, log in jobs}
        for f in concurrent.futures.as_completed(futs):
            if f.result() != 0:
                failed.append(futs[f])
    if failed:
        sys.exit(f"FATAL: {len(failed)} of {len(jobs)} runs exited non-zero, for example "
                 f"{sorted(failed)[0][0]}; see {sorted(failed)[0][1]}")


def by_accession(folder, suffix):
    """assembly accession -> the one file of `folder` named <accession>_..._<suffix>."""
    out = {}
    for f in sorted(os.listdir(folder)):
        if not f.endswith(suffix):
            continue
        acc = "_".join(f.split("_")[:2])
        lib.norm_accession(acc)
        if acc in out:
            sys.exit(f"FATAL: {folder} holds two files for {acc}: {os.path.basename(out[acc])} and {f}")
        out[acc] = os.path.join(folder, f)
    return out


def read_ani(fp):
    """reference accession -> (ANI, fragments aligned, fragments total), as fastANI wrote them."""
    out = {}
    for line in open(fp):
        _q, r, ani, fa, ft = line.split()
        out["_".join(os.path.basename(r).split("_")[:2])] = (ani, fa, ft)
    return out


def search(vsearch, queries, out, threads, log):
    """Step 2: every record of the campaign's 16S database within SEARCH_ID of a query."""
    if run_logged([vsearch, "--usearch_global", queries, "--db", bc.REFSEQ_16S, "--id", SEARCH_ID,
                   "--maxaccepts", "0", "--maxrejects", "0", "--userout", out,
                   "--userfields", "query+target+id", "--threads", str(threads), "--quiet"], log) != 0:
        sys.exit(f"FATAL: the vsearch search failed; see {log}")


def control(vsearch, searched, rep, record, asm_of, workdir, threads):
    """seed -> (its rows at ANI >= 95 to another assembly, how many of them name an assembly the search
    of step 2 returns from the seed's LactoTypeDB record), per seed the campaign searched."""
    q = os.path.join(workdir, "control_queries.fasta")
    with open(q, "w") as fh:
        fh.write("".join(f">{s}\n{record[rep[s]['lpsn_id']]}\n" for s in searched
                         if rep[s]["lpsn_id"] in record))
    hits = os.path.join(workdir, "control_hits.tsv")
    search(vsearch, q, hits, threads, os.path.join(workdir, "control_search.log"))
    net = collections.defaultdict(set)
    for line in open(hits):
        qid, t, _i = line.rstrip("\n").split("\t")
        net[qid].add(asm_of[t])
    out = {}
    for s in sorted(net):
        n = caught = 0
        with open(os.path.join(bc.SC_OUT, f"{s}_pctid_ani.txt"), newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    ani = float(r["ani"])
                except ValueError:
                    continue
                if ani >= bc.ANI_SAME_SPECIES and r["subject_assembly"] != s:
                    n += 1
                    caught += r["subject_assembly"] in net[s]
        out[s] = (n, caught)
    return out


def fastani_jobs(refs_by_seed, seed_genome, folder):
    os.makedirs(folder)
    jobs = []
    for seed in sorted(refs_by_seed):
        rl = os.path.join(folder, f"{seed}.list")
        with open(rl, "w") as fh:
            fh.write("".join(f"{p}\n" for p in refs_by_seed[seed]))
        jobs.append((seed, ["fastANI", "--query", seed_genome[seed], "--refList", rl,
                            "--output", os.path.join(folder, f"{seed}.txt"), "--threads", ANI_THREADS,
                            "--minFraction", MIN_FRACTION], os.path.join(folder, f"{seed}.log")))
    return jobs


def main():
    a = parse_args()
    paths.require_inputs(required(a))
    import unified_score as us  # reads canonical_label_map.tsv on import, so after the check

    if os.path.exists(a.workdir):
        sys.exit(f"FATAL: {a.workdir} exists; give a new working folder")
    os.makedirs(a.workdir)
    lib.assert_tool_version("fastANI", ["fastANI", "--version"], r"version (\d+\.\d+)",
                            version.FASTANI_VERSION, "fastANI decides admission at ANI >= 95")
    vsearch = shutil.which("vsearch") or "vsearch"
    print(f"vsearch: {paths.check_vsearch(vsearch)}")

    sp = bc.seed_species()
    seeds = bc.clean_seeds()
    never = [s for s in seeds if not os.path.exists(os.path.join(bc.SC_OUT, f"{s}_pctid_ani.txt"))]
    seed_genome = {s: lib.staged_genome_path(s, a.genomes) for s in seeds}
    missing = sorted(s for s, p in seed_genome.items() if p is None)
    if missing:
        sys.exit(f"FATAL: {len(missing)} seed genomes are absent from {a.genomes}, for example {missing[:3]}")
    print(f"clean seed roster {len(seeds)}; searched by the campaign {len(seeds) - len(never)}; "
          f"never searched {len(never)}")

    # 1. the queries
    rep = {r["accession"]: r for r in csv.DictReader(open(bc.SEEDS_MAP))}
    record = {}
    for head, s in lib.read_fasta(RELEASE_FASTA):
        record[re.search(r"\|lpsn=(\d+)\|", head).group(1)] = s
    rna = by_accession(RNA_DIR, "_rna_from_genomic.fna")
    qrows, n_src = [], collections.Counter()
    with open(os.path.join(a.workdir, "queries.fasta"), "w") as fq:
        for s in never:
            lid = rep[s]["lpsn_id"]
            if lid in record:
                seq, src = record[lid], "LactoTypeDB record"
            else:
                seq = ""
                for head, x in lib.read_fasta(rna[s]) if s in rna else []:
                    if PGAP_16S in head and len(x) > len(seq):
                        seq = x
                src = "longest genome copy" if seq else "none"
            n_src[src] += 1
            if seq:
                fq.write(f">{s}\n{seq}\n")
            qrows.append((s, sp[s], lid, why_not_searched(rna.get(s)), src, len(seq)))
    with open(os.path.join(a.workdir, "queries.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["seed", "name", "lpsn_id", "why_not_searched", "query_source", "query_len"])
        w.writerows(qrows)
    print(f"queries: {dict(n_src)}; why the campaign never searched them: "
          f"{dict(collections.Counter(r[3] for r in qrows))}")

    # 2. the search, and the control
    hits = os.path.join(a.workdir, "hits.tsv")
    search(vsearch, os.path.join(a.workdir, "queries.fasta"), hits, a.threads, os.path.join(a.workdir, "search.log"))
    asm_of, by_asm = {}, collections.defaultdict(list)
    for line in open(ACCESSIONS):
        sid, acc = line.rstrip("\n").split("\t")[:2]
        asm_of[sid] = acc
        by_asm[acc].append(sid)
    cand, unmapped = collections.defaultdict(set), set()
    for line in open(hits):
        q, t, _i = line.rstrip("\n").split("\t")
        if t not in asm_of:
            unmapped.add(t)
        elif asm_of[t] != q:
            cand[q].add(asm_of[t])
    if unmapped:
        sys.exit(f"FATAL: {len(unmapped)} search targets are absent from {ACCESSIONS}, e.g. {sorted(unmapped)[:3]}")
    print(f"search at {SEARCH_ID}: {len(cand)} of {len(never)} seeds return a candidate; "
          f"{sum(len(v) for v in cand.values())} candidate pairs")
    searched = [s for s in seeds if s not in set(never)]
    ctrl = control(vsearch, searched, rep, record, asm_of, a.workdir, a.threads)
    print(f"control: from {len(ctrl)} of the {len(searched)} searched seeds, the search returns the assembly of "
          f"{sum(c for _n, c in ctrl.values())} of the campaign's {sum(n for n, _c in ctrl.values())} rows at "
          f"ANI >= {bc.ANI_SAME_SPECIES:g}")
    query_of = {r[0]: r[3:6] for r in qrows}
    roster = [[s, sp[s], "no", *query_of[s], "", ""] if s in query_of else
              [s, sp[s], "yes", "", "LactoTypeDB record" if rep[s]["lpsn_id"] in record else "none",
               len(record.get(rep[s]["lpsn_id"], "")), *ctrl.get(s, ("", ""))] for s in seeds]
    # A candidate whose genome the cache lacks cannot be compared. It is named here and in the
    # working folder, and the pairs it leaves out are counted.
    genomes = by_accession(GENOME_DIR, "_genomic.fna")
    absent = sorted({x for v in cand.values() for x in v} - set(genomes))
    if absent:
        n = sum(1 for v in cand.values() for x in v if x in set(absent))
        open(os.path.join(a.workdir, "candidates_without_genome.txt"), "w").write("".join(f"{x}\n" for x in absent))
        print(f"  {len(absent)} candidate genomes are absent from {GENOME_DIR} and not compared, "
              f"leaving out {n} candidate pairs: {absent}")
        cand = {s: v - set(absent) for s, v in cand.items() if v - set(absent)}

    # 3. ANI of each seed to its candidates, and admission
    run_all(fastani_jobs({s: [genomes[x] for x in sorted(v)] for s, v in cand.items()}, seed_genome,
                         os.path.join(a.workdir, "ani_net")), a.ani_jobs)
    ani = {}
    for s in cand:
        for acc, v in read_ani(os.path.join(a.workdir, "ani_net", f"{s}.txt")).items():
            ani[(s, acc)] = v
    computed = {(s, x) for s, v in cand.items() for x in v}
    admitted = collections.defaultdict(set)
    for (s, acc), v in ani.items():
        if float(v[0]) >= bc.ANI_SAME_SPECIES:
            admitted[acc].add(s)
    tm, qc = bc.type_material_cores(), quarantine.load_quarantine()
    with open(BENCHMARK, newline="") as fh:
        held = {quarantine.accession_core(r["assembly"]) for r in csv.DictReader(fh, delimiter="\t")}
    kind, new = collections.Counter(), set()
    for acc in sorted(admitted):
        core = quarantine.accession_core(acc)
        k = ("type material, left out" if core in tm else "quarantined, left out" if core in qc else
             "already in the conspecific set" if core in held else "admitted")
        kind[k] += 1
        if k == "admitted":
            new.add(acc)
    print(f"ANI results {len(ani)} of {len(computed)} pairs; assemblies at ANI >= {bc.ANI_SAME_SPECIES:g} "
          f"to a never-searched seed {len(admitted)}: {dict(kind)}")

    # 4. ANI of each admitted assembly to every other seed of its genus, then the labels
    genus = lambda seed: sp[seed].split()[0]
    genera = {acc: {genus(s) for s in admitted[acc]} for acc in new}
    more = collections.defaultdict(list)
    for s in seeds:
        if s in sp:
            more[s] = [genomes[x] for x in sorted(new)
                       if genus(s) in genera[x] and x != s and (s, x) not in computed]
    more = {s: v for s, v in more.items() if v}
    run_all(fastani_jobs(more, seed_genome, os.path.join(a.workdir, "ani_genus")), a.ani_jobs)
    for s in more:
        for acc, v in read_ani(os.path.join(a.workdir, "ani_genus", f"{s}.txt")).items():
            if (s, acc) in ani:
                sys.exit(f"FATAL: the pair {s} {acc} was compared twice")
            ani[(s, acc)] = v
    pairs = {k: v for k, v in ani.items() if k[1] in new and float(v[0]) >= bc.ANI_SAME_SPECIES}
    closest, within = bc.closest_by_assembly({k: float(v[0]) for k, v in pairs.items()}, sp)
    relabelled = sum(1 for acc in new if closest[acc][0] not in admitted[acc])
    print(f"genus-wide comparisons: {sum(len(v) for v in more.values())} pairs from {len(more)} seeds; "
          f"{relabelled} of {len(new)} admitted assemblies are closest to a seed whose search did not "
          f"return them")

    # 5. the sequences and their region inserts
    seqs = bc.load_16s()
    rows = []
    for acc in sorted(new):
        seed, best = closest[acc]
        for sid in by_asm[acc]:
            if sid in seqs and len(seqs[sid]) >= MIN_16S_LEN:
                rows.append([sid, acc, seed, sp[seed], f"{best:g}", ";".join(sorted(within[acc]))])
    rows.sort()
    lib.require_nonempty(rows, "the relaxed search admitted no 16S sequence")
    qdir = os.path.join(a.workdir, "queries_by_level")
    os.makedirs(qdir)
    level_seqs = {"full_length": [(r[0], seqs[r[0]]) for r in rows]}
    for p in fallback.load_primers():
        fwd, rev = fallback.region_tiers(p)
        level_seqs[p["region"]] = [(sid, ins) for sid, s in level_seqs["full_length"]
                                   for ins in [fallback.cut_region(s.upper(), fwd, rev)[0]] if ins]
    for lv, recs in level_seqs.items():
        with open(os.path.join(qdir, f"{lv}.fasta"), "w") as fh:
            fh.write("".join(f">{sid}\n{s}\n" for sid, s in recs))
    print(f"sequences: {len(rows)} from {len(new)} assemblies, labelled with "
          f"{len({species_rank(r[3]) for r in rows})} species; inserts per level: "
          f"{ {lv: len(v) for lv, v in level_seqs.items()} }")

    # 6. Unassigner
    os.makedirs(os.path.join(a.workdir, "cells"))
    cells = [(label, lv, fa, os.path.join(a.workdir, "cells", f"{tag}__{lv}"))
             for label, tag, fa, levels in references(a) for lv in levels or us.LEVELS]
    jobs = [(f"{label} {lv}", ["bash", os.path.join(HERE, "one_cell.sh"), os.path.join(qdir, f"{lv}.fasta"),
                               fa, out, "hard"], f"{out}.log")
            for label, lv, fa, out in cells if level_seqs[lv]]
    # Unassigner writes a reference's .udb index on its first use. One cell per reference runs alone
    # first, so cells started together never read an index another is still writing.
    first = [next(j for j in jobs if j[1][3] == fa) for fa in dict.fromkeys(j[1][3] for j in jobs)]
    run_all(first, 1)
    run_all([j for j in jobs if j not in first], a.cells)

    # 7. the scores
    exp = {r[0]: us.LAB2SP.get(r[3]) or us.collapse(r[3]) for r in rows}
    own = {r[0]: {us.LAB2SP.get(x) or us.collapse(x) for x in r[5].split(";") if x} for r in rows}
    out_rows = []
    for label, lv, _fa, out in cells:
        raw = us.read_unassigner_cell(os.path.join(out, "unassigner_output.tsv"), "falsenovelty") \
            if level_seqs[lv] else {}
        stray = sorted(set(qid.split()[0] for qid in raw) - set(exp))
        if stray:
            sys.exit(f"FATAL: {out} scores queries this run did not write, e.g. {stray[:3]}")
        d = {qid: (exp[qid.split()[0]], mset) for qid, mset in raw.items()}
        for rule, closest_only in (("within95", False), ("closest", True)):
            c, n, _ein = us.score_cell(d, "falsenovelty", closest_only=closest_only, within=own)
            out_rows.append([label, lv, rule, len(level_seqs[lv]), n, c["correct1"], c["wrong1"],
                             c["ambiguous"], c["none"]])

    # The deposited tables, written once every step above has completed.
    with open(OUT_FASTA, "w", newline="\n") as fh:
        fh.write("".join(f">{r[0]} {r[3]}\n{seqs[r[0]]}\n" for r in rows))
    for path, fields, body in ((OUT_SEQS, SEQ_FIELDS, rows),
                               (OUT_PAIRS, bc.PAIR_FIELDS,
                                sorted([s, acc, *pairs[(s, acc)]] for s, acc in pairs)),
                               (OUT_CELLS, CELL_FIELDS, out_rows),
                               (OUT_ROSTER, ROSTER_FIELDS, roster)):
        with open(path, "w", newline="\n") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(fields)
            w.writerows(body)
    print(f"\nwrote {OUT_FASTA}, {OUT_SEQS}, {OUT_PAIRS}, {OUT_CELLS} and {OUT_ROSTER}\n")
    print(f"{'reference':34s} {'level':12s} {'rule':9s} {'scored':>6s} {'resolved':>8s} {'misassigned':>11s}  "
          f"correct share of single-species calls")
    for r in out_rows:
        single = r[5] + r[6]
        share = f"{100 * r[5] / single:.2f}%" if single else "n/a"
        print(f"{r[0]:34s} {r[1]:12s} {r[2]:9s} {r[4]:6d} {r[5]:8d} {r[6]:11d}  {share}")


if __name__ == "__main__":
    main()
