# Worked example: one food amplicon study

The four steps of `workflow/classify_amplicons.sh` run unmodified on one published food amplicon
survey, plus the two case-specific row tables built from the result.

The code ships here. The derived tables do not, because they are regenerable from it and large
enough to dominate the deposit. Running the three commands below rebuilds them.

## The study

Poirier et al. 2023, a longitudinal survey of two fresh meat production lines in France, poultry and
raw pork sausage, contributing 435 samples amplified over V3-V4 and sequenced on Illumina MiSeq.

| | |
|---|---|
| citation | Poirier S, Coeuret G, Champomier-Vergès M-C, et al. 2023. Holistic integration of omics data reveals the drivers that shape the ecology of microbial meat spoilage scenarios. Front Microbiol 14:1286661. https://doi.org/10.3389/fmicb.2023.1286661 |
| FoodMicrobionet study | ST283 |
| Sequence Read Archive | SRP186244 (BioProject PRJNA522361) |
| variant table | FoodMicrobionet 5.1.2 mindata release (Parente 2026, https://doi.org/10.5281/zenodo.18590893) |
| region | V3-V4 |

FoodMicrobionet records the assignment method per study, and for ST283 it is
`dada2::assignTaxonomy` against SILVA v138.2, which is the same function and release step 1 uses.
The rows FoodMicrobionet files in the *Lactobacillaceae* are what `build_queries.py` extracts, so a
variant this study holds that FoodMicrobionet filed elsewhere is absent before step 1 runs. The
conditioning removes variants and admits none, so every count from this study is a lower bound.
After the justConcatenate sequences are dropped, 11,612 distinct sequences of 420 nt remain.

## Inputs you supply

- FoodMicrobionet's amplicon sequence variant table for the study, as TSV, with the columns
  `study_accn`, `asv_index`, `sequence`, `rev_compl_flag` and `fmbn_genus_v138_1`
- FoodMicrobionet's own Studies table, as TSV. The amplicon region is read from its `region`
  field, because region is a property of the study's protocol
- the workflow environment, from `bash workflow/env/build_env.sh`, activated

## Running it

    conda activate ltdb_classifier

    # 1. the query set: one record per distinct sequence, keyed on a content hash
    python bin/build_queries.py <asvs.tsv> ST283 outputs/queries \
        --studies-tsv <studies.tsv>

    # 2. the four classification steps
    bash ../classify_amplicons.sh \
        --input outputs/queries/queries.fasta \
        --region V3-V4 \
        --outdir outputs/results

    # 3. the case-specific tail
    bash bin/run_downstream.sh --results outputs/results --queries outputs/queries

Step 2 takes the region from `--region`. Step 3 reads it back from the query set's own
`feat_region.tsv`, so the two are the same value and a disagreement stops the run.

## What each step writes

| Step | Writes | Holds |
|---|---|---|
| 1 | `outputs/queries/queries.fasta` | one record per distinct sequence |
| 1 | `outputs/queries/queries_occurrences.tsv` | how many times each sequence was seen, and under which FoodMicrobionet genus |
| 1 | `outputs/queries/feat_region.tsv` | the study's amplicon region, per feature |
| 2 | `outputs/results/run/` | the per-step tables of steps 1 to 3 |
| 2 | `outputs/results/rank_calls/feature_rank_calls.tsv` | one reported rank per variant |
| 3 | `outputs/results/run/stage3/nearest_type_strain.tsv` | the nearest described type strain of every candidate, and whether its neighbourhood pins one genus |
| 3 | `outputs/results/rows/` | the two row tables, by SILVA genus and by nearest genus |

## Outside this repository

The figures. Their scripts import a style module from a separate project, so they are drawn
elsewhere from the tables above. Those tables are the result of the worked example and stand
without them.

## Reading the result

`bin/build_rows.py` groups by the genus SILVA named at step 1, and separately by the nearest
described genus for the variants no described species is compatible with. A variant whose nearest
relative sits in a collapse group spanning two genera abstains rather than being assigned to
whichever genus sorted first, so a low attributable share is a statement about what the region can
resolve there. `workflow/attribution.py` holds that rule.

The eight values `outcome` takes are listed in `workflow/README.md`.
