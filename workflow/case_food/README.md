# Worked example: one food amplicon study

The four steps of `workflow/classify_amplicons.sh` run unmodified on one published food amplicon
survey, plus the two case-specific row tables built from the result.

The code ships here. The derived tables do not, because they are regenerable from it and large
enough to dominate the deposit. Running the four commands below rebuilds them.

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

The genus labels are those of the FoodMicrobionet 5.1.2 release's SILVA v138.2 set
(`mindata_B_SILVAv138_2`), which FoodMicrobionet's 16S pipeline assigns with
`dada2::assignTaxonomy`, the function and release step 1 uses. The study record's own `tax_database`
field reads `SILVA v138_1`. The rows FoodMicrobionet files in the *Lactobacillaceae* are what
`build_queries.py` extracts, so a variant this study holds that FoodMicrobionet filed elsewhere is
absent before step 1 runs. The conditioning removes variants and admits none, so every count from
this study is a lower bound. After the justConcatenate sequences are dropped, 11,612 distinct
sequences of 420 nt remain.

## Inputs you supply

- FoodMicrobionet's amplicon sequence variant table for the study, as TSV, with the columns
  `study_accn`, `asv_index`, `sequence`, `rev_compl_flag` and `fmbn_genus_v138_1`. The genus column
  keeps the name `case_parente/extract_asvs.R` gives it whichever set of mindata objects it reads.
  The table the article's run read holds the labels of the SILVA v138.2 set, and records that set in
  an `fmbn_release` column, which `case_parente/extract_asvs.R` does not write. `build_queries.py`
  copies the labels into the `fmbn_genera` column of `queries_occurrences.tsv`, and no later step of
  the worked example reads that column
- the study's mindata object from the FoodMicrobionet 5.1.2 mindata release,
  `mindata_B_SILVAv138_2/SRP186244_mindata.RDS`, which carries the per-sample read counts of every
  variant the study holds. `bin/export_seqtab.R` reads it and needs `Biostrings`, which the `dada2`
  environment of step 1 carries
- FoodMicrobionet's own Studies table, as TSV. The amplicon region is read from its `region`
  field, because region is a property of the study's protocol
- the workflow environment, from `bash workflow/env/build_env.sh`, activated

## Running it

    conda activate ltdb_classifier

    # 1. the query set: one record per distinct sequence, keyed on a content hash. The study is
    #    named by its accession in the table's study_accn column, SRP186244.
    python bin/build_queries.py <asvs.tsv> SRP186244 outputs/queries \
        --studies-tsv <studies.tsv>

    # 1b. the per-sample read counts of every variant the study holds, for the chimera screen, and
    #     the study's taxonomy table, which the abundance test of bin/neighbourhood_tests.py reads,
    #     run with the R of the dada2 environment step 1 uses
    conda run -n dada2 Rscript bin/export_seqtab.R <SRP186244_mindata.RDS> outputs/queries/seqtab.tsv \
        outputs/queries/taxonomy.tsv

    # 2. the four classification steps, step 1 batched as the article's run was
    bash ../classify_amplicons.sh \
        --input outputs/queries/queries.fasta \
        --region V3-V4 \
        --outdir outputs/results \
        --seqtab outputs/queries/seqtab.tsv \
        --chunks 4 --threads-per-chunk 6

    # 3. the case-specific tail
    bash bin/run_downstream.sh --results outputs/results --queries outputs/queries

`classify_amplicons.sh` writes `feat_region.tsv` from `--region`, and steps 3 and 4 read it. Step 2
reads no region. `run_downstream.sh` takes the region from the query set's own `feat_region.tsv`,
which `build_queries.py` writes from the Studies table, and nothing compares that file with the one
`--region` produced.

## Reproducing the article's counts

Step 1 seeds the random number generator at 100 once per batch, so a sequence's bootstrap draws
depend on which sequences share its batch. The article's run classified the 11,612 variants in four
batches of 2,903, every fourth variant in input order to one batch, each on six threads, which is
what `--chunks 4 --threads-per-chunk 6` does. A run with those flags reproduces the article's
outcome table byte for byte, with the outcome values named as in this release. The rename table in
`workflow/README.md` gives their v1.0.0 names. The outcome table,
`outputs/results/rank_calls/feature_rank_calls.tsv`, has sha256
`91b7bc2dc20bb4e13d00f9964533999e4592f43203a8bbc6b04bbe3f0877ab87`. The article's step 1 table,
`outputs/results/run/stage1_all.tsv`, has sha256
`7a7a470fedb610adc58f4115e5c1d70cccde0c24831473504cda8405c3aeb699`. A re-run's step 1 table differs
from it in a few rows, because between runs of one batching, on six or eight threads, the bootstrap
values of a few variants differ by one point (5 to 7 of the 11,612 variants in each of four pairs of
runs), with no family verdict changed. In a run as one batch, the default, 26 variants leave the
family and 26 others enter it, and the run reports 333 candidate undescribed units in place of 332.
The four batches run concurrently, each holding its own copy of the SILVA training set, and
`--max-concurrent` limits how many run at once.

## What each step writes

Commands are numbered as in "Running it" above.

| Command | Writes | Holds |
|---|---|---|
| 1 | `outputs/queries/queries.fasta` | one record per distinct sequence |
| 1 | `outputs/queries/queries_occurrences.tsv` | how many FoodMicrobionet rows carry each sequence, and under which genus |
| 1 | `outputs/queries/feat_region.tsv` | the study's amplicon region, per feature |
| 1b | `outputs/queries/seqtab.tsv` | the read count of every variant in every sample it occurs in |
| 1b | `outputs/queries/taxonomy.tsv` | each variant's FoodMicrobionet ranks, total reads and number of samples |
| 2 | `outputs/results/chimera/` | the chimera screen's calls, which `bin/chimera_crosscheck_silva.py` reads |
| 2 | `outputs/results/feat_region.tsv` | the region `--region` sets, which steps 3 and 4 read |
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

## Analyses reported in the article's supplement

- `bin/chimera_calibration.py` and `bin/chimera_calibration_dada2.R` measure how often each de novo
  chimera detector calls planted chimeras, and planted real type-strain inserts, chimeric on this
  study's own samples.
- `bin/chimera_calibration_hardneg.py` measures how often `--uchime_denovo` calls real near-parent
  sequences chimeric. These are the V3-V4 inserts of the rrn copies of the type genomes of each
  sample's leading genus, planted beside the sample's own variants.
- `bin/chimera_tests_dada2.R`, `bin/chimera_tests_vsearch.py` and
  `bin/candidates_by_chimera_test.py` give the candidates the workflow returns under each de novo
  chimera test and vote rule, every other step held fixed, with their reads and recurrence. The
  tests include `--uchime_denovo` at abundance skew 16, and the rules include a vote that calls a
  variant chimeric only where every sample holding it does.
- `bin/chimera_crosscheck_silva.py` tests whether the screen's calls agree with `--uchime_ref`,
  which uses no abundance, run against the SILVA training set step 1 reads. It also tests whether
  any variant found verbatim in a SILVA record is called chimeric, with controls for both checks
  and the parents behind each call.
- `bin/neighbourhood_tests.py` tests whether the largest candidate neighbourhood reflects the
  reference's coverage, a region that draws unrelated sequences, or the genus's share of the reads,
  with `--taxonomy outputs/queries/taxonomy.tsv`. With `--submitted-results` it also counts how
  many of a v1.0.0 run's candidates nearest that genus the chimera screen withdraws.
- `../sensitivity_ani_bound.py` scores the conspecific benchmark at a stricter ANI bound (`--bound`,
  96 by default).

The v1.0.0 run that `--submitted-results` reads is the worked example under tag v1.0.0, over the
same queries and the same step 1 table. Set `$W` to this folder once the four commands above have
run. Then run, from the `workflow/case_food` folder of a checkout of tag v1.0.0:

    bash ../classify_amplicons.sh --input $W/outputs/queries/queries.fasta --region V3-V4 \
        --outdir $W/outputs/results_v1.0.0 --from-stage1 $W/outputs/results/run/stage1_all.tsv
    bash bin/run_downstream.sh --results $W/outputs/results_v1.0.0 --queries $W/outputs/queries

then, back in this folder:

    python bin/neighbourhood_tests.py --results outputs/results --seqtab outputs/queries/seqtab.tsv \
        --taxonomy outputs/queries/taxonomy.tsv --queries outputs/queries/queries.fasta \
        --outdir outputs/neighbourhood --submitted-results outputs/results_v1.0.0

Tag v1.0.0 searches for its conda environments under `~/miniforge3` and `~/miniconda3` only, so its
run needs the `ltdb_classifier` and `dada2` environments in one of those installations.
