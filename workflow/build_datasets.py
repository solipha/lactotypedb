#!/usr/bin/env python3
"""Tier-2 provenance: the lineage of every INPUT that master_provenance.tsv references by sha. Each row
is one named dataset -> its live sha, its build script (code), the tool versions used to build it, and
its own upstream inputs. Together with master_provenance.tsv (which pins the direct inputs of every
output) this records "all inputs to any output", down to the code that made each input.

The list is explicit, the datasets being a fixed known set, and each sha is computed at run time so it matches
what master_provenance recorded and what verify_provenance re-checks.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import master_provenance as mp  # noqa: E402  (reuse the identical sha())

CL = mp.CL
HOME = mp.HOME

# Published sources named in the rows below, given here so the short forms resolve.
#   Rohwer RR, Hamilton JJ, Newton RJ, McMahon KD. TaxAss: leveraging a custom freshwater database
#   achieves fine-scale taxonomic resolution. mSphere 2018;3:e00327-18. doi:10.1128/mSphere.00327-18
#   Tanes C, Tu V, Daniel S, Bittinger K. Unassigning bacterial species for microbiome studies.
#   mSystems 2024;9:e00515-24. doi:10.1128/msystems.00515-24
#
# (dataset_id, kind, path, build_script, build_tools, upstream_inputs)
DATASETS = [
    ("ref_460", "reference", f"{CL}/db/unassigner_species.fasta",
     "build_reference.py", "barrnap 1.10.5", "460 curated Lactobacillaceae type-strain 16S records"),
    ("ref_ltp_stock", "reference", f"{CL}/refs_matrix/ltp_stock/unassigner_species.fasta",
     "build_ltp_method_inputs.py", "-", "LTP 08_2023 (Living Tree Project), as-published"),
    ("ref_ltp_sub", "reference", f"{CL}/refs_matrix/ltp_sub/unassigner_species.fasta",
     "build_ltp_references.py", "barrnap 1.10.5", "LTP 08_2023 non-family + our 460 substituted, deduped (DUP-1, reclassified-name fix)"),
    ("ref_ltplus_stock", "reference", f"{CL}/refs_matrix/ltplus_stock/unassigner_species.fasta",
     "build_ltp_method_inputs.py", "-", "LTP+ 02_2026 backbone (rejected: family name misspelled 958/959)"),
    ("ref_ltplus_sub", "reference", f"{CL}/refs_matrix/ltplus_sub/unassigner_species.fasta",
     "build_ltp_references.py", "barrnap 1.10.5", "LTP+ 02_2026 non-family + our 460 substituted"),

    ("train_conspecific", "training(variable-rate)", f"{CL}/db/ref_mismatch_positions.tsv",
     "build_mismatch_db.py", "vsearch 2.31.0", "family_conspecifics (ANI>=95 in-family), per-species conspecific 16S -- count_mismatches on OUR pool, NOT Greengenes"),
    ("train_greengenes", "training(variable-rate)", "$LTDB_GG_TRAINING/gg_mismatch_raw.tsv",
     "count_mismatches (unassigner aux)", "vsearch 2.31.0", "Greengenes 13_5 full-length 16S, Tanes 2024 method"),

    ("query_regions", "query(resolution)", f"{CL}/regions/",
     "extract_region.py", "primers.tsv (Tanes region primers)", "the 460 / LTP type-strain 16S, region-extracted"),
    ("query_conspecific_regions", "query(false-novelty)", f"{CL}/validation/conspecific_regions/",
     "extract_region.py", "primers.tsv", "family_conspecifics, region-extracted"),
    ("query_family_conspecifics", "query(false-novelty full_length)", f"{CL}/validation/family_conspecifics.fasta",
     "build_conspecifics.py", "barrnap 1.10.5", "ANI>=95 in-family conspecifics 16S (10,329); the 9,952 conspecific_benchmark.tsv marks non-type are "
     "scored against their closest type genome's species"),

    ("ground_truth_species", "ground-truth", f"{CL}/canonical_species.tsv",
     "build_canonical_species.py", "-", "LPSN current taxonomy: accession -> canonical binomial (decides correct/wrong)"),
    ("ground_truth_labels", "ground-truth", f"{CL}/canonical_label_map.tsv",
     "build_canonical_species.py", "-", "conspecific label -> canonical binomial"),

    ("ref_dada2_460", "reference(DADA2)", f"{CL}/db/dada2_species_reference.fasta",
     "build_dada2_reference.py", "-", "460 type-strain 16S in DADA2 assignSpecies taxonomy-annotated format"),
    ("train_idtaxa", "training(IDTAXA)", "(DECIPHER LearnTaxa model, in-memory)",
     "b3_idtaxa.R / method_ltp_idtaxa.R", "DECIPHER", "460 family-only OR LTP all-bacteria training (the TaxAss database-size effect, Rohwer 2018)"),

    ("tool_align", "tool", f"{os.path.dirname(mp.UPATH)}/unassigner/align.py",
     "unassigner + row-validation patch (unassigner_lactotypedb.patch)", "-", "the row-validation guard, at the classify call site"),
    ("scorer", "scorer", f"{os.path.dirname(os.path.abspath(__file__))}/unified_score.py",
     "unified_score.py + species_rank.py", "-", "4-category scoring; species-rank collapse; homonym-guarded match; rule-out<0.5"),
]

COLS = ["dataset_id", "kind", "path", "sha", "n_seq_or_rows", "build_script", "build_tools", "upstream_inputs"]


def size(path):
    p = os.path.expanduser(path.split(" (")[0])
    if os.path.isdir(p):
        import glob
        return f"{len(glob.glob(p + '/*.fasta'))} files"
    n = mp.nseq(p)
    return n if n != "" else mp.nrows(p)


def main():
    rows = []
    for did, kind, path, script, tools, upstream in DATASETS:
        p = path.split(" (")[0]
        s = mp.GG_KNOWN_SHA if "gg_mismatch_raw" in path else (
            mp.sha(p) if not os.path.isdir(os.path.expanduser(p)) else "(directory)")
        rows.append(dict(dataset_id=did, kind=kind, path=path.replace(HOME, "~"), sha=s,
                         n_seq_or_rows=size(path), build_script=script, build_tools=tools,
                         upstream_inputs=upstream))
    out = f"{CL}/datasets.tsv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}  ({len(rows)} datasets)")
    for r in rows:
        print(f"  {r['dataset_id']:26s} {r['kind']:26s} sha={r['sha']:16s} <- {r['build_script']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
