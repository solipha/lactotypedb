#!/usr/bin/env python3
"""Choose one 16S sequence per code, write the FASTA, and diff it against the previous release.

The copy policy is declared in operons.py and applied here. A code's type genomes are
tried in the declared rank order; the first that yields a copy satisfying the policy
supplies the sequence. A code with no type genome, or none yielding a usable copy, falls
back to the 16S accession LPSN publishes. A code with neither abstains, and says so.

The diff is by sha256 of the sequence, per name. Byte-equality with the previous release is not
asserted: sequences are expected to move, and a frozen expectation punishes a correct fix.
"""

from __future__ import annotations

import collections
import os
import re
import sys

import pandas as pd
from Bio import Align

import checks  # noqa: F401
import lib
import operons
import schemas
import snapshot
import sources
import version
from operons import LONGEST_COPY_FRACTION, MIN_16S_LEN

TABLES = snapshot.TABLES
OUT = snapshot.OUT

CHANGELOG = lib.schema(
    "changelog",
    columns=["name", "status", "old_source", "new_source", "old_len", "new_len", "note"],
    key=["name"],
)

_aligner = Align.PairwiseAligner(
    mode="global", match_score=0, mismatch_score=-1, open_gap_score=-1, extend_gap_score=-1
)


def distance(a: str, b: str) -> int:
    return 0 if a == b else int(-_aligner.score(a, b))


# CSV cell formatters, identical to build.py's, so a table this module writes is byte-for-byte what
# build.py would have written (write_table requires every cell to be a str).
def _s(x) -> str:
    return "" if x is None else str(x)


def _b(x) -> str:
    return "true" if x else "false"


# ---- family-coherence guard -----------------------------------------------------------
# Every 16S admitted to the reference must be coherent with Lactobacillaceae. A contaminant
# whose 16S assembled complete (an E. coli copy in a "Levilactobacillus tujiorum" type genome)
# scores ~77% to the family and would otherwise be chosen as complete + ribovore-passing; a
# taxon reclassified out of the family (Lachnospira rogosae, ~79%) has no genome to catch it and
# must be stopped at the deposited-16S tier. The comparator is the independent RefSeq NR_
# Lactobacillaceae type-strain set already acquired for tier 3. The family boundary has its one
# definition, and its source, in version.py.
FAMILY_BOUNDARY = version.FAMILY_BOUNDARY

# vsearch computes the coherence identities that drive the contamination quarantine, and it
# shells out from PATH, so a wrong version moves the scores and the quarantine set. The pinned
# value is imported, not typed here, so the pin has one definition across the tree.
VSEARCH = ("vsearch", ["vsearch", "--version"], r"vsearch\s+v?(\d+\.\d+\.\d+)",
           version.VSEARCH_VERSION,
           "a different vsearch moves the family-coherence identities that decide which genomes "
           "are quarantined for contamination")


def family_best_id(seq_by_sha: dict[str, str], workdir: str) -> dict[str, float]:
    """sha256 -> best % identity to the RefSeq NR_ Lactobacillaceae comparator. Within the
    family a copy matches a congener far above FAMILY_BOUNDARY; a contaminant/out-of-family
    sequence falls well below it."""
    if not seq_by_sha:
        return {}
    lib.assert_tool_version(*VSEARCH)
    # The comparator is the acquired RefSeq NR_ Lactobacillaceae 16S snapshot, an NCBI
    # acquisition (public-domain, part of the frozen snapshot, ships with the deposit), so nothing
    # third-party is bundled. Only the recorded percent-identity depends on the reference set; the
    # quarantine set, the abstentions and the emitted FASTA do not.
    comp = snapshot.optional("refseq_nr")
    if comp is None:
        raise lib.LactoError(
            "no family-coherence comparator: refseq_nr has not been acquired "
            "(run.sh acquire refseq_nr).")
    comparator = comp.path
    os.makedirs(workdir, exist_ok=True)
    names = {f"c{i:06d}": sha for i, sha in enumerate(lib.stable_sorted(seq_by_sha))}
    qfa = os.path.join(workdir, "coherence_q.fa")
    lib.write_fasta([(n, seq_by_sha[sha]) for n, sha in names.items()], qfa, wrap=60)
    out = os.path.join(workdir, "coherence.txt")
    lib.run_cmd(["vsearch", "--usearch_global", qfa, "--db", comparator,
                 "--id", "0.40", "--iddef", "2", "--strand", "both",
                 "--maxaccepts", "0", "--maxrejects", "0",
                 "--userout", out, "--userfields", "query+id2"], quiet=True)
    best = {sha: 0.0 for sha in seq_by_sha}
    for line in lib.read_text_lf(out).split("\n"):
        if not line:
            continue
        q, idv = line.split("\t")
        v = float(idv)
        if v > best[names[q]]:
            best[names[q]] = v
    return best


# ---- tier 3: RefSeq NR_ curated 16S -------------------------------------------------
# Header shapes, both common in RefSeq NR_:
#   '<acc> <Genus species[ subsp. x]> strain <strain> 16S ribosomal RNA, <complete|partial> ...'
#   '<acc> <Genus species[ subsp. x]> <collection number(s)> 16S ribosomal RNA, <complete|partial> ...'
# The 'strain' keyword is optional: 29/542 records omit it, so requiring it would silently drop
# those records. The organism is anchored as a binomial so the strain (whatever follows, e.g.
# 'ATCC 14869 = DSM 20054') is captured whole.
_NR_HEADER = re.compile(
    r"^(\S+)\s+([A-Z][a-z]+ [a-z][a-z-]*(?: subsp\. [a-z][a-z-]*)?)\s+(?:strain\s+)?"
    r"(.+?)\s+16S ribosomal RNA,\s+(complete|partial)"
)


def _norm_strain(s: str) -> str:
    """'JCM 1123' and 'JCM1123' are one strain; a trailing type-marker T is dropped."""
    t = re.sub(r"\s+", "", s).upper()
    return re.sub(r"(?<=\d)T$", "", t)


def _load_refseq_nr() -> dict | None:
    """OrganismName -> [ {acc, seq, strain, complete, len} ], from the acquired NR_ fasta."""
    src = snapshot.optional("refseq_nr")
    if not src:
        return None
    recs: dict[str, list[dict]] = collections.defaultdict(list)
    for head, seq in lib.read_fasta(src.path):
        m = _NR_HEADER.match(head)
        if not m:
            continue
        recs[m.group(2)].append({
            "acc": m.group(1), "seq": seq.upper(), "strain": m.group(3),
            "complete": m.group(4) == "complete", "len": len(seq),
        })
    return recs


def _nr_for_code(cid: int, code_row, nr: dict, idx) -> tuple[str, str] | None:
    """The tier-3 join, requiring an exact name (resolving through LPSN) and a verified type strain.

    A RefSeq NR_ record is admissible for a code only if the name it is filed under
    resolves to that code (never a substring), and the strain it names is one of the code's
    LPSN type-strain designations. Absent a strain match, the record is not shown to come from
    the type strain, and the code abstains rather than accept an unverified sequence.
    """
    cid = int(cid)  # the codes table hands us a str; lookup_name returns an int. Compare as int.
    ts = code_row.type_strain_names
    ts_norm = {_norm_strain(x) for x in ts.split(";")} if ts else set()
    if not ts_norm:
        return None
    cands: list[dict] = []
    for organism, records in nr.items():
        _, rid, _ = idx.lookup_name(organism)
        if rid != cid:
            continue
        for r in records:
            # a record may name several equivalent deposits: 'ATCC 14869 = DSM 20054 = JCM 1059'
            strains = {_norm_strain(x) for x in re.split(r"[;,=]", r["strain"])}
            namb = sum(1 for ch in r["seq"] if ch not in "ACGT")
            if (r["len"] >= MIN_16S_LEN and (ts_norm & strains)
                    and namb <= sources.MAX_DEPOSITED_IUPAC_FRACTION * r["len"]):
                cands.append(r)
    if not cands:
        return None
    cands.sort(key=lambda r: (0 if r["complete"] else 1, -r["len"], r["acc"]))  # complete > longest > lowest acc
    return cands[0]["acc"], cands[0]["seq"]


# ---- tier 4: INSDC type-strain 16S ---------------------------------------------------
def _load_insdc_16s() -> dict | None:
    """lpsn_id (str) -> {'accession','strain','seq'}, from the tier-4 fasta + its sibling csv."""
    src = snapshot.optional("insdc_16s")
    if not src:
        return None
    seqs = {h.split()[0]: s.upper() for h, s in lib.read_fasta(src.path)}
    meta = os.path.join(os.path.dirname(src.path), "insdc_16s.csv")
    out: dict[str, dict] = {}
    for r in lib.read_table(meta).itertuples(index=False):
        if r.accession in seqs:
            out[r.lpsn_id] = {"accession": r.accession, "strain": r.strain, "seq": seqs[r.accession]}
    return out


def _insdc_for_code(cid, code_row, insdc: dict) -> tuple[str, str] | None:
    """Re-verify the tier-4 record at consumption (recompute; do not trust metadata):
    the /strain must still intersect the code's LPSN type designations, and the sequence must
    still clear the length threshold and the deposited-record IUPAC cap."""
    rec = insdc.get(str(cid))
    if rec is None:
        return None
    ts = code_row.type_strain_names
    ts_norm = {_norm_strain(x) for x in ts.split(";") if len(_norm_strain(x)) >= 4} if ts else set()
    rec_strains = {_norm_strain(x) for x in re.split(r"[;,=]", rec["strain"]) if len(_norm_strain(x)) >= 4}
    if not (ts_norm & rec_strains):
        return None
    seq = rec["seq"]
    namb = sum(1 for ch in seq if ch not in "ACGT")
    if len(seq) < MIN_16S_LEN or namb > sources.MAX_DEPOSITED_IUPAC_FRACTION * len(seq):
        return None
    return rec["accession"], seq


def load_operon_seqs() -> dict[tuple[str, str, str], str]:
    """(accession, locus, method) -> sequence, re-read from the staged files.

    The operons table carries a sha256, not a sequence. Hash the bytes; never trust a
    provenance column, not even one this build wrote on a previous run.
    """
    import operons as op

    seqs: dict[tuple[str, str, str], str] = {}
    tg = lib.read_table(f"{TABLES}/type_genomes.csv")
    tg = tg[tg["passes_mimag"] != "false"]  # admission gate: rejected genomes were never staged
    work = lib.run_scratch("ltdb_emit_")
    for acc in lib.stable_sorted(set(tg["accession"])):
        pg = f"data/pgap/{acc}.rna.fna.gz"
        copies = op.pgap_copies(pg) if os.path.exists(pg) else []
        for c in copies:
            c["length"] = len(c["seq"])
            c["n_ambiguous"] = op.n_ambiguous(c["seq"])
        if not any(op.eligible(c) for c in copies):
            g = lib.staged_genome_path(acc)
            if g is None:
                raise lib.LactoError(
                    f"{lib.GENOME_DIR}/{acc}.fna[.gz] absent; run stage before emit")
            bc = op.barrnap_copies(g, work)
            for c in bc:
                c["length"] = len(c["seq"])
                c["n_ambiguous"] = op.n_ambiguous(c["seq"])
            copies += bc
        per = collections.defaultdict(list)
        for c in copies:
            per[(c["extraction_method"], c["contig"])].append(c)
        for (_m, contig), cs in per.items():
            for k, c in enumerate(sorted(cs, key=lambda x: (x["start"], x["end"])), 1):
                seqs[(acc, f"{contig}#{k}", c["extraction_method"])] = c["seq"]
    return seqs


def main() -> int:
    lib.assert_deterministic_env()
    lib.provenance(lib)

    codes = lib.read_table(f"{TABLES}/codes.csv")
    tgen = lib.read_table(f"{TABLES}/type_genomes.csv")
    asm = lib.read_table(f"{TABLES}/assemblies.csv").set_index("accession")
    ops = lib.read_table(f"{TABLES}/operons.csv")
    print(f"codes {len(codes)}   type_genomes {len(tgen)}   operon copies {len(ops)}")

    raw_asm = {r["AssemblyAccession"]: r for r in sources.load_assemblies(snapshot.path("assembly"))}
    idx = sources.LpsnIndex(sources.load_lpsn(snapshot.path("lpsn")))  # for the tier-3 name join
    seqs = load_operon_seqs()
    print(f"re-extracted {len(seqs)} operon sequences from the staged files")

    # sha256 of the re-extracted bytes must match what operons.csv recorded
    mism = [k for k, s in seqs.items()
            if lib.sha256_seq(s) != ops.set_index(["accession", "locus", "extraction_method"]).loc[k, "sha256"]]
    if mism:
        raise lib.LactoError(f"{len(mism)} operon sequences disagree with operons.csv sha256, e.g. {mism[:3]}")
    print("every re-extracted sequence hashes to the value operons.csv recorded")

    # ---- Guard A: screen every operon copy for family coherence. A single copy
    # below the family boundary condemns the whole assembly (contamination is not guaranteed to stop at the
    # 16S) -- it represents nothing here and must also be dropped from genome-level work (ANI/dDDH),
    # for which it is written to qc_contaminated_genomes.csv.
    cwork = lib.run_scratch("ltdb_coherence_")
    coh = family_best_id({lib.sha256_seq(s): s for s in seqs.values()}, cwork)
    genome_min_coh: dict[str, float] = {}
    for (acc, _locus, _method), s in seqs.items():
        genome_min_coh[acc] = min(genome_min_coh.get(acc, 100.0), coh[lib.sha256_seq(s)])
    contaminated = {acc for acc, v in genome_min_coh.items() if v < FAMILY_BOUNDARY}
    for acc in lib.stable_sorted(contaminated):
        print(f"  CONTAMINATED {acc}: an operon copy is {genome_min_coh[acc]:.1f}% to the family "
              f"(< {FAMILY_BOUNDARY}); distrusting the whole assembly")

    by_code_genomes = collections.defaultdict(list)
    for r in tgen.itertuples(index=False):
        if r.passes_mimag != "false":  # admission gate: CheckM-rejected genomes cannot contribute
            by_code_genomes[r.lpsn_id].append(r.accession)

    ops_by_gm = collections.defaultdict(list)
    for r in ops.itertuples(index=False):
        ops_by_gm[(r.accession, r.extraction_method)].append(r)

    def ranked_genomes(cid):
        """Type genomes of a code in policy order (sources.rank_type_genome), with quarantined
        assemblies removed (a distrusted assembly represents nothing). Shared by the
        16S-source selection and the representative_genome table so the two cannot diverge."""
        return [a for a in sorted(by_code_genomes.get(cid, []),
                                  key=lambda a: sources.rank_type_genome(raw_asm[a]))
                if a not in contaminated]

    # ---- selection ------------------------------------------------------------------
    rows, abstained, descended, no_type = [], [], [], []
    for c in codes.itertuples(index=False):
        chosen = None
        ranked = ranked_genomes(c.lpsn_id)
        for gi, acc in enumerate(ranked):
            for method in ("pgap", "barrnap"):
                cand = [
                    r for r in ops_by_gm.get((acc, method), [])
                    if r.is_partial == "false" and int(r.n_ambiguous) == 0
                    and int(r.length) >= MIN_16S_LEN and r.ribovore_pass == "true"
                ]
                if not cand:
                    continue
                longest = max(int(r.length) for r in cand)
                window = [r for r in cand if int(r.length) >= LONGEST_COPY_FRACTION * longest]
                pick = min(window, key=lambda r: (r.contig, int(r.start)))
                shas = lib.stable_sorted({r.sha256 for r in cand})
                spread = 0
                if len(shas) > 1:
                    uniq = {r.sha256: seqs[(r.accession, r.locus, r.extraction_method)] for r in cand}
                    spread = max(distance(uniq[a], uniq[b]) for i, a in enumerate(shas) for b in shas[i + 1:])
                chosen = (acc, method, pick, len(cand), spread)
                if gi > 0:
                    descended.append((c.name, ranked[0], acc))
                break
            if chosen:
                break

        if chosen:
            acc, method, pick, ncop, spread = chosen
            rows.append({
                "lpsn_id": c.lpsn_id, "name": c.name, "source": "genome", "source_accession": acc,
                "locus": pick.locus, "extraction_method": method, "length": pick.length,
                "n_ambiguous": pick.n_ambiguous,
                "n_copies": str(ncop), "intragenomic_spread": str(spread), "sha256": pick.sha256,
            })
        elif not ranked:
            no_type.append(c)
        else:
            abstained.append((c.name, "type genomes exist but no copy satisfies the policy", ranked))

    print(f"\ncodes represented from a genome: {len(rows)}")
    print(f"  needed to descend past the top-ranked type genome: {len(descended)}")
    print(f"codes with no type genome at all: {len(no_type)}")
    print(f"codes whose type genomes yield no usable copy: {len(abstained)}")
    for n, why, r in abstained:
        print(f"    {n:<48} {len(r)} type genome(s)")

    # ---- fallback ladder: tier 2 (NCBI Nucleotide 16S), tier 3 (RefSeq NR_) ----------
    # Every tier is the *type strain*. The ladder never falls back to a non-type genome.
    need = {c.lpsn_id: c for c in no_type} | {
        c.lpsn_id: c for c in codes.itertuples(index=False) if c.name in {a[0] for a in abstained}
    }
    fallback_seqs: dict[str, str] = {}
    nuc = snapshot.optional("nucleotide")
    if nuc:
        fallback_seqs = {h.split()[0]: s.upper() for h, s in lib.read_fasta(nuc.path)}
        print(f"\ntier 2  LPSN-designated NCBI Nucleotide 16S: {len(fallback_seqs)} sequences ({nuc.date})")
    else:
        print(f"\ntier 2  nucleotide snapshot absent; run `acquire nucleotide`. "
              f"{len(need)} codes will fall through to tier 3.")

    tier2_fail: list[tuple[int, object, str]] = []  # (lpsn_id, code row, why tier-2 failed)
    for cid, c in sorted(need.items()):
        accn = c.lpsn_16s_accession
        if not accn:
            tier2_fail.append((cid, c, "LPSN publishes no 16S accession"))
            continue
        key = next((k for k in fallback_seqs if k.split(".")[0] == accn.split(".")[0]), None)
        if key is None:
            tier2_fail.append((cid, c, f"LPSN 16S {accn} not fetched or not gene-length"))
            continue
        s = fallback_seqs[key]
        # The minimum length is a property of the sequence, not of how it was obtained.
        # Accepting a 1396 nt LPSN record while rejecting a 1397 nt genome copy would be
        # incoherent, so the same bound applies to both.
        if len(s) < MIN_16S_LEN:
            tier2_fail.append((cid, c, f"LPSN 16S {key} is {len(s)} nt, below the {MIN_16S_LEN} nt minimum"))
            continue
        namb = sum(1 for ch in s if ch not in "ACGT")
        # A deposited record tolerates <=1% IUPAC ambiguity; a genome copy tolerates none.
        if namb > sources.MAX_DEPOSITED_IUPAC_FRACTION * len(s):
            tier2_fail.append((cid, c, f"LPSN 16S {key} has {namb} IUPAC bases, "
                                       f"above the {sources.MAX_DEPOSITED_IUPAC_FRACTION:.0%} tolerance"))
            continue
        # Guard A/B: a deposited 16S that is not coherent with the family cannot
        # represent a Lactobacillaceae code. This is how a taxon reclassified out of the family
        # (Lachnospira rogosae, ~79%), which has no genome for the per-copy screen to catch, is
        # kept out -- it falls through to abstention rather than pollute the reference.
        scoh = family_best_id({lib.sha256_seq(s): s}, cwork)[lib.sha256_seq(s)]
        if scoh < FAMILY_BOUNDARY:
            tier2_fail.append((cid, c, f"LPSN 16S {key} is {scoh:.1f}% to the family "
                                       f"(< {FAMILY_BOUNDARY}); not a Lactobacillaceae 16S"))
            continue
        rows.append({
            "lpsn_id": cid, "name": c.name, "source": "lpsn_16s", "source_accession": key,
            "locus": "", "extraction_method": "", "length": str(len(s)),
            "n_ambiguous": str(namb),
            "n_copies": "1", "intragenomic_spread": "", "sha256": lib.sha256_seq(s),
        })

    # ---- tier 3: RefSeq NR_ curated 16S; tier 4: INSDC type-strain 16S. Both hold type-strain
    #      records: tier 3 needs the name to resolve to the code and the strain to be one of its LPSN
    #      type-strain designations, and tier 4 needs the /strain to be a verified type designation.
    nr = _load_refseq_nr()
    insdc = _load_insdc_16s()

    def _deposited_row(cid, c, source, acc, seq):
        rows.append({
            "lpsn_id": cid, "name": c.name, "source": source, "source_accession": acc,
            "locus": "", "extraction_method": "", "length": str(len(seq)),
            "n_ambiguous": str(sum(1 for ch in seq if ch not in "ACGT")),
            "n_copies": "1", "intragenomic_spread": "", "sha256": lib.sha256_seq(seq),
        })
        fallback_seqs[acc] = seq  # so the FASTA writer can find the bytes

    still_abstain: list[tuple[str, str]] = []
    for cid, c, why2 in tier2_fail:
        pick = _nr_for_code(cid, c, nr, idx) if nr else None
        if pick is not None:
            _deposited_row(cid, c, "refseq_nr", *pick)
            print(f"tier 3  {c.name:<44} recovered from RefSeq {pick[0]}")
            continue
        pick4 = _insdc_for_code(cid, c, insdc) if insdc else None
        if pick4 is not None:
            _deposited_row(cid, c, "insdc_16s", *pick4)
            print(f"tier 4  {c.name:<44} recovered from INSDC {pick4[0]}")
            continue
        still_abstain.append((c.name, why2 + "; no verified RefSeq NR_ or INSDC type-strain 16S"))

    print(f"codes represented from RefSeq NR_ (tier 3): {sum(1 for r in rows if r['source'] == 'refseq_nr')}")
    print(f"codes represented from INSDC type-strain 16S (tier 4): {sum(1 for r in rows if r['source'] == 'insdc_16s')}")
    print(f"codes abstaining: {len(still_abstain)}")
    for n, why in lib.stable_sorted(still_abstain):
        print(f"    {n:<48} {why}")

    # ---- Guard invariant: every represented 16S is family-coherent ---------------------------
    rep_seq = {r["lpsn_id"]: (seqs[(r["source_accession"], r["locus"], r["extraction_method"])]
                              if r["source"] == "genome" else fallback_seqs[r["source_accession"]])
               for r in rows}
    rep_coh = family_best_id({lib.sha256_seq(s): s for s in rep_seq.values()}, cwork)
    out_of_family = lib.stable_sorted(
        (cid for cid, s in rep_seq.items() if rep_coh[lib.sha256_seq(s)] < FAMILY_BOUNDARY))
    if out_of_family:
        raise lib.LactoError(
            f"{len(out_of_family)} represented 16S are out-of-family (< {FAMILY_BOUNDARY}%): "
            + ", ".join(f"{cid}={rep_coh[lib.sha256_seq(rep_seq[cid])]:.1f}%" for cid in out_of_family[:5]))
    print(f"    PASS  every represented 16S is family-coherent (>= {FAMILY_BOUNDARY}%)")
    # non-vacuity: the guard must reject a known out-of-family sequence
    es = next(iter(dict(lib.read_fasta("data/qc/known_out_of_family_ecoli_16s.fasta")).values())).upper()
    if family_best_id({lib.sha256_seq(es): es}, cwork)[lib.sha256_seq(es)] >= FAMILY_BOUNDARY:
        raise lib.VacuousCheck("the family-coherence guard did not reject a known E. coli 16S; "
                               "it cannot be shown to catch a contaminant")
    print("    non-vacuous: the guard rejects a known E. coli 16S")
    # QC report for the genome-level consumer: assemblies distrusted for contamination
    qc = pd.DataFrame(
        [{"accession": a, "min_copy_family_id": f"{genome_min_coh[a]:.1f}",
          "action": "distrusted: 16S pooling + genome-level work"}
         for a in lib.stable_sorted(contaminated)],
        columns=["accession", "min_copy_family_id", "action"])
    lib.write_table(qc, f"{TABLES}/qc_contaminated_genomes.csv",
                    lib.schema("qc_contaminated_genomes",
                               columns=["accession", "min_copy_family_id", "action"],
                               key=["accession"]))
    print(f"qc_contaminated_genomes.csv  {len(qc)} rows")

    reps = pd.DataFrame(rows, columns=list(schemas.REPRESENTATIVES.columns))
    h = lib.write_table(reps, f"{TABLES}/representatives.csv", schemas.REPRESENTATIVES)
    print(f"\nrepresentatives.csv  {len(reps)} rows  sha256 {h[:16]}")

    # ---- genome-level representative + full type-genome ranking (contamination-aware) ----
    # Selected here, downstream of the operon-coherence screen, from the same ranked list the 16S
    # source uses. Selecting it upstream of that screen would let a contaminated assembly whose
    # whole-genome CheckM passed (a small foreign fraction that still supplies an intact foreign
    # copy) be named representative. A code whose every admitted type genome is quarantined has
    # no genome representative and is absent here, exactly as its 16S source abstains.
    repg_rows, rank_rows, would_pick_contaminated = [], [], []
    for c in codes.itertuples(index=False):
        cands = sorted(by_code_genomes.get(c.lpsn_id, []),
                       key=lambda a: sources.rank_type_genome(raw_asm[a]))
        if not cands:
            continue
        clean = ranked_genomes(c.lpsn_id)
        top = clean[0] if clean else None
        if cands[0] in contaminated:
            would_pick_contaminated.append(c.lpsn_id)  # the top-ranked genome is quarantined
        for rk, acc in enumerate(cands, 1):
            a = raw_asm[acc]
            rank_rows.append({
                "lpsn_id": _s(c.lpsn_id), "name": c.name, "rank": _s(rk), "accession": acc,
                "is_refseq": _b(acc.startswith("GCF_")), "assembly_status": a["AssemblyStatus"],
                "contig_n50": _s(a["ContigN50"]),
                "checkm_completeness": _s(a.get("CheckmCompleteness", "")),
                "checkm_contamination": _s(a.get("CheckmContamination", "")),
                "quarantined": _b(acc in contaminated), "selected": _b(acc == top),
            })
        if top is not None:
            b = raw_asm[top]
            repg_rows.append({
                "lpsn_id": _s(c.lpsn_id), "name": c.name, "accession": top,
                "n_type_genomes": _s(len(cands)),  # count of admitted type genomes, including any quarantined
                "is_refseq": _b(top.startswith("GCF_")), "assembly_status": b["AssemblyStatus"],
                "contig_n50": _s(b["ContigN50"]),
            })
    # Guard: a quarantined assembly is never named a representative.
    named = [r["accession"] for r in repg_rows if r["accession"] in contaminated]
    if named:
        raise lib.LactoError(f"quarantined assemblies named as genome representatives: {named[:5]}")
    # Non-vacuity: the screen is shown to change a real selection -- without it, these
    # codes' top-ranked type genome is the quarantined one it now skips.
    if not would_pick_contaminated:
        raise lib.VacuousCheck("no code's top-ranked type genome is quarantined; the representative "
                               "contamination screen cannot be shown to change any selection")
    print(f"    PASS  no quarantined assembly is a genome representative "
          f"(non-vacuous: {len(would_pick_contaminated)} would be selected without the screen)")
    repg = pd.DataFrame(repg_rows, columns=list(schemas.REPRESENTATIVE_GENOME.columns))
    hg = lib.write_table(repg, f"{TABLES}/representative_genome.csv", schemas.REPRESENTATIVE_GENOME)
    print(f"representative_genome.csv  {len(repg)} rows  sha256 {hg[:16]}")
    rankdf = pd.DataFrame(rank_rows, columns=list(schemas.TYPE_GENOME_RANKING.columns))
    hr = lib.write_table(rankdf, f"{TABLES}/type_genome_ranking.csv", schemas.TYPE_GENOME_RANKING)
    print(f"type_genome_ranking.csv  {len(rankdf)} rows  sha256 {hr[:16]}")

    # ---- the complete database ledger: every in-scope code, represented or abstained -----
    rep_by_id = {r["lpsn_id"]: r for r in rows}
    abstain_by_name = dict(still_abstain)
    ledger_rows = []
    for c in codes.itertuples(index=False):
        r = rep_by_id.get(c.lpsn_id)
        if r is not None:
            ledger_rows.append({"lpsn_id": c.lpsn_id, "name": c.name, "rank": c.rank,
                                "status": "represented", "source": r["source"],
                                "source_accession": r["source_accession"], "length": r["length"],
                                "n_ambiguous": r["n_ambiguous"], "reason": ""})
        else:
            ledger_rows.append({"lpsn_id": c.lpsn_id, "name": c.name, "rank": c.rank,
                                "status": "abstained", "source": "", "source_accession": "",
                                "length": "", "n_ambiguous": "",
                                "reason": abstain_by_name.get(c.name, "not represented")})
    ledger = pd.DataFrame(ledger_rows, columns=list(schemas.DATABASE_LEDGER.columns))
    lh = lib.write_table(ledger, f"{TABLES}/database_ledger.csv", schemas.DATABASE_LEDGER)
    # the ledger must account for every code exactly once (set equality, not a count)
    if set(ledger["lpsn_id"]) != set(codes["lpsn_id"]):
        raise lib.LactoError("database_ledger is not a partition of the in-scope codes")
    st = collections.Counter(ledger["status"])
    print(f"database_ledger.csv  {len(ledger)} rows  sha256 {lh[:16]}   {dict(sorted(st.items()))}")

    # ---- invariants -------------------------------------------------------------------
    lib.run_check("every_code_represented_or_abstains",
                  (set(codes["lpsn_id"]), set(reps["lpsn_id"]), {c.lpsn_id for c in codes.itertuples(index=False)
                                                                 if c.name in {a[0] for a in still_abstain}}))
    print("    PASS  every_code_represented_or_abstains  (set equality, not a count)")
    # Feed the check the real ambiguity counts, not a constant: a constant 0 would make the
    # ambiguity branch incapable of firing whatever the data held.
    policy_rows = [{"lpsn_id": r.lpsn_id, "source": r.source,
                    "n_ambiguous": int(r.n_ambiguous), "length": int(r.length)}
                   for r in reps.itertuples(index=False)]
    lib.run_check("representatives_obey_copy_policy", policy_rows)
    print("    PASS  representatives_obey_copy_policy")

    # The ambiguity branch cannot fire on genome rows, because the copy filter upstream
    # already removed them. Exercise it against the input the defect lives in.
    ambiguous_copies = [{"lpsn_id": r.lpsn_id, "source": "genome",
                         "n_ambiguous": int(r.n_ambiguous), "length": int(r.length)}
                        for r in ops.itertuples(index=False)
                        if r.is_partial == "false" and int(r.n_ambiguous) > 0]
    lib.require_nonempty(ambiguous_copies,
                         "no complete 16S copy carries an ambiguous base, so the ambiguity filter "
                         "removed nothing and cannot be shown to work")
    try:
        lib.run_check("representatives_obey_copy_policy", ambiguous_copies)
    except lib.CheckFailed as e:
        print(f"    FAIL  the same check, run upstream on the {len(ambiguous_copies)} complete copies "
              f"that DO carry ambiguity:\n          {e}")
    else:
        raise lib.VacuousCheck("the ambiguity check did not fire on ambiguous copies")

    namb = [r for r in reps.itertuples(index=False) if int(r.n_ambiguous) > 0]
    print(f"\n  representatives carrying ambiguous bases: {len(namb)} "
          f"(all from LPSN-published records; every genome-derived copy has zero)")
    for r in sorted(namb, key=lambda x: -int(x.n_ambiguous))[:5]:
        print(f"    {r.n_ambiguous:>3} in {r.length} nt   {r.name:<44} {r.source_accession}")

    # ---- FASTA -------------------------------------------------------------------------
    name_seq = {}
    alias = dict(zip(codes["lpsn_id"], codes["alias_name"]))
    recs = []
    for r in reps.itertuples(index=False):
        s = (seqs[(r.source_accession, r.locus, r.extraction_method)] if r.source == "genome"
             else fallback_seqs[r.source_accession])
        head = (f"{r.name}|lpsn={r.lpsn_id}|source={r.source}|acc={r.source_accession}"
                f"|locus={r.locus}|method={r.extraction_method}|len={r.length}")
        if alias.get(r.lpsn_id):
            head += f"|alias={alias[r.lpsn_id]}"
        recs.append((head, s))
        name_seq[r.name] = s
    fa = f"{OUT}/lactotypedb.fasta"
    fh = lib.write_fasta(recs, fa, wrap=0)
    print(f"\n{fa}  {len(recs)} sequences  sha256 {fh[:16]}")

    # ---- the changelog -----------------------------------------------------------------
    # Diff this build against the previous release (snapshot.previous_release(), resolved from
    # version.RELEASES). The baseline is that release's FASTA, header
    # "name|lpsn=..|source=..|acc=..|..", so the name is field 0 and the representative accession is
    # the acc=.. field. When there is no earlier release, `old` is empty and every code is new.
    prev = snapshot.previous_release()
    old = {}
    if prev is None:
        print("\nchangelog baseline: none (initial release); every code is reported new")
    else:
        for head, s in lib.read_fasta(prev.path):
            f = head.split("|")
            n = f[0]
            acc = next((p.split("=", 1)[1] for p in f[1:] if p.startswith("acc=")), "")
            if n in old:
                raise lib.LactoError(f"previous release {prev.name} carries {n!r} twice")
            old[n] = {"source": acc, "seq": s.upper()}
        print(f"\nchangelog baseline: {prev.name}, {len(old)} sequences (sha {prev.sha256[:16]})")

    src_of = dict(zip(reps["name"], reps["source_accession"]))
    code_names = set(codes["name"])

    # The changelog must partition every name in either artefact. Iterating over
    # previous-union-represented would silently omit a code that is both new and abstaining.
    drows = []
    for n in lib.stable_sorted(set(old) | code_names):
        if n in old and n in name_seq:
            same = lib.sha256_seq(old[n]["seq"]) == lib.sha256_seq(name_seq[n])
            note = "" if same else f"edit_distance={distance(old[n]['seq'], name_seq[n])}"
            src_note = "" if old[n]["source"] == src_of[n] else f"source {old[n]['source']} -> {src_of[n]}"
            drows.append({"name": n, "status": "unchanged" if same else "sequence_changed",
                          "old_source": old[n]["source"], "new_source": src_of[n],
                          "old_len": str(len(old[n]["seq"])), "new_len": str(len(name_seq[n])),
                          "note": "; ".join(x for x in (note, src_note) if x)})
        elif n in name_seq:
            drows.append({"name": n, "status": "added", "old_source": "", "new_source": src_of[n],
                          "old_len": "", "new_len": str(len(name_seq[n])),
                          "note": "new in this release" if prev else "initial release"})
        elif n in code_names:
            drows.append({"name": n, "status": "abstained",
                          "old_source": old[n]["source"] if n in old else "", "new_source": "",
                          "old_len": str(len(old[n]["seq"])) if n in old else "", "new_len": "",
                          "note": "no usable 16S in any tier"})
        else:
            drows.append({"name": n, "status": "removed", "old_source": old[n]["source"], "new_source": "",
                          "old_len": str(len(old[n]["seq"])), "new_len": "",
                          "note": f"not in this release (was {old[n]['source']})"})
    changelog = pd.DataFrame(drows, columns=list(CHANGELOG.columns))
    if set(changelog["name"]) != (set(old) | code_names):
        raise lib.LactoError("the changelog is not a partition of the previous release and this release's codes")
    dh = lib.write_table(changelog, f"{OUT}/{snapshot.CHANGELOG_NAME}", CHANGELOG)
    st = collections.Counter(changelog["status"])
    print(f"{snapshot.CHANGELOG_NAME}  {len(changelog)} rows  sha256 {dh[:16]}")
    base = prev.name if prev else "(none, initial release)"
    print(f"  baseline {base}: {len(old)} previous sequences vs {len(code_names)} release codes")
    print(f"\n  {dict(sorted(st.items()))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
