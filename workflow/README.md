# LactoTypeDB amplicon workflow

Assigns each amplicon sequence variant the deepest taxonomic rank its own evidence supports, and
abstains above that rank. This is the current workflow, for the current database, v1.2.0. The runs the
published article reports were made with v1.1.0 ([`article_v1.1.0/`](../article_v1.1.0/README.md)).

**Jump to:** [Set up once](#set-up-once) | [Run](#run) | [A short test run](#a-short-test-run) | [What to expect from a region](#what-to-expect-from-a-region) | [The four steps](#the-four-steps) | [Reading the result](#reading-the-result) | [Citing the tools](#citing-the-tools)

## Set up once

On Linux with conda and about 5 GB of free memory, from the folder of the repository:

```bash
conda env create -f workflow/env/environment.yml       # Unassigner and vsearch, in the environment ltdb_classifier
conda create -n dada2 --override-channels -c conda-forge -c bioconda r-base=4.5.3 bioconductor-dada2=1.38.0
mkdir -p ~/databases/SILVA                    # the SILVA training set for DADA2, 140 MB
curl -L -o ~/databases/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz \
  https://zenodo.org/api/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz/content
```

## Run

```bash
conda activate ltdb_classifier
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/ \
    --seqtab counts.tsv
```

The result is `results/rank_calls/feature_rank_calls.tsv`, one row per variant that belongs to the family: its rank,
and every species it cannot be told from.

**`--input`** holds one sequence per variant, without primers, adapters and barcodes. **`--region`** takes one of the nine
names in the table below. **`--seqtab`** is the study's read counts, a tab-separated table with the columns `sample`,
`sequence` and `count` and one row per variant and sample. Include every variant the study observed, inside the family and
outside it, because the parent of a chimera can belong to any taxon in the sample. From a DADA2 sequence table `seqtab`
(samples in rows), both files can be written so:

```r
seqs <- colnames(seqtab)
writeLines(paste0(">ASV", seq_along(seqs), "\n", seqs), "queries.fasta")
idx <- which(seqtab > 0, arr.ind = TRUE)
write.table(data.frame(sample = rownames(seqtab)[idx[, 1]], sequence = seqs[idx[, 2]], count = seqtab[idx]),
            "counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

The run stops at once, and says why, where a file cannot be read, a sequence holds another letter than A, C, G and T
(a base N matches any base in the searches), most sequences still carry a primer, or most do not lie in the region given.
Files saved on Windows, small letters, and names such as `ASV1;size=100;` are read. Give each run a folder of its own.

Without `--seqtab` the workflow runs, the chimera screen is not applied, and every output row records
that it was not. `--chimera-jobs` sets how many samples the screen tests at once (default 8). Any
other option is passed to `pipeline/run_pipeline.sh`, among them `--chunks`, `--threads-per-chunk`
and `--silva-trainset`.

## A short test run

`example/queries.fasta` holds six V3-V4 sequences, one for each kind of result. The run takes one to three
minutes:

```bash
bash workflow/classify_amplicons.sh --input workflow/example/queries.fasta --region V3-V4 --outdir example_out/
cut -f1-7 example_out/rank_calls/feature_rank_calls.tsv | diff - workflow/example/expected.tsv && echo same
```

| Query | Result | Why |
|---|---|---|
| *Lactobacillus acetotolerans* | species | V3-V4 separates it from every other species |
| *Dellaglioa algida* | genus, 3 species | V3-V4 cannot separate it from *D. carnosa* and *D. kimchii* |
| *Latilactobacillus sakei* | family, 10 species | the species it cannot be told from belong to three genera |
| *Weissella uvarum* | genus, 7 species | the reference has no full sequence of it, and the per-region set adds its name |
| a made-up sequence | candidate undescribed species | 4% of its positions differ from a known species |
| *Escherichia coli* | no row | step 1 places it outside the family |

The column `compatible_species` names the 3, 10 and 7 species.

## What to expect from a region

The workflow's result for the type strains' own sequences, cut to each region (`outputs/classifier/regions/`, those
without an ambiguous base). The right species was never ruled out, and no other species was named.

| Region | Sequences | one species | one genus | family | not placed in the family by step 1 |
|---|---|---|---|---|---|
| V1-V2 | 456 | 191 | 265 | 0 | 0 |
| V1-V3 | 455 | 152 | 303 | 0 | 0 |
| V3 | 463 | 60 | 346 | 57 | 0 |
| V3-V4 | 461 | 34 | 337 | 90 | 0 |
| V3-V5 | 461 | 29 | 338 | 94 | 0 |
| V4 | 463 | 17 | 198 | 248 | 0 |
| V4-V5 | 463 | 11 | 221 | 231 | 0 |
| V5-V6 | 459 | 15 | 273 | 169 | 2 |
| V6 | 461 | 55 | 248 | 110 | 48 |

V6 alone, about 60 nt, is too short for step 1 to place every variant of the family. A species is ruled out at 97.5%
identity, so the workflow names fewer species than differ in sequence. *Lacticaseibacillus paracasei* is named at no region. At
V1-V2 *L. casei* alone remains beside it, because the 16S record (D16549.1) of *Lactobacillus casei* subsp.
*pseudoplantarum*, which LPSN holds as a subspecies of *L. casei*, is almost identical to that of *L. paracasei*.
[`species_by_region.csv`](../outputs/v1.2.0/species_by_region.csv) counts the differences themselves.

## The four steps

| Step | What runs | Decides |
|---|---|---|
| 1. Family and genus | `dada2::assignTaxonomy` against SILVA v138.2 | whether the variant belongs to the *Lactobacillaceae* |
| 2. Species rule-out | `unassign --type_strain_fasta` against LactoTypeDB | which of the family's species the variant cannot be told apart from |
| 3. Artefact cascade | a per-sample de novo chimera screen and a fallback search over every in-family variant, then ordered `vsearch` searches of the empty sets, then de novo clustering | whether a variant is a chimera, and whether an empty compatible set is a candidate or an artefact |
| 4. Reported rank | the reporting rule, applied to the output of steps 2 and 3 | the deepest rank the evidence supports |

Step 3 applies a chimera screen and ordered filters, and step 4 applies the reporting rule. Species
names come from the reference given to step 2 and, for five of the six type strains without a record,
from the region inserts that step 3 searches: the per-region fallback set and the inserts cut from
their rrn copies.

Pairing a DADA2 taxonomic assignment with an Unassigner species rule-out follows Tanes et al.
(2024), who classified representative sequences with both. Steps 3 and 4 are introduced here.

Step 3 screens every in-family variant for chimeras and against the fallback inserts, and runs its
other filters on the empty sets. After step 3, a compatible set of one species is a species name.
Several species within one genus name the genus. Several genera name the family.

### Step 3 in detail

The letters are the filter labels of `pipeline/stage3_novelty.sh` and its output files.

1. **Chimera screen**, filter a, `pipeline/chimera_screen.py`. `vsearch --uchime_denovo` at its
   default parameters runs on each sample separately, over every variant observed in that sample,
   each carrying its read count in that sample as its abundance. A variant is chimeric where more
   than half of the samples it occurs in call it chimeric. The screen applies to every in-family
   variant, because a chimera of two described species can be compatible with one of them or with a
   set. Before its verdicts are written, synthetic two-parent chimeras of the most abundant variants
   of the deepest sample that can supply them are planted in a copy of that sample. The run stops if
   no sample can supply one, or if none of them is called chimeric. A borderline verdict counts as
   not chimeric. A table of occurrence counts, in which every count is 1, stops the run, because the
   de novo test requires a parent at least twice as abundant as the variant it tests.
   `pipeline/test_chimera_screen.py` holds a case for each of these stops and cases that fail on a
   broken vote rule, and `bash src/run.sh test` runs it.
2. **Fallback screen**, filter g. Every in-family variant is searched against the per-region inserts
   of the type strains the reference abstains on, at 97.5% identity (Unassigner's `min_id` of 0.975
   at step 2). An empty set that matches is returned to step 4 as that species. A non-empty set that
   matches gains the matched name before step 4 counts it. An abstaining type strain with no insert
   at the variant's region is searched there through the region inserts that the fallback set's
   primer rule cuts from its type genome's rrn copies in the multicopy set. Without this search,
   filter c would withdraw that strain's variants as further rrn copies. A strain none of whose
   copies yields the insert stays untested at that region. The match is a vsearch identity and does
   not reproduce Unassigner's rule-out model, so a name added this way rests on weaker evidence than
   the set it joins, and the `evidence` column marks it.
3. The empty sets that remain are then searched against **further rrn copies**, filter c, and
   **conspecifics**, filter d. The identity is taken over the whole variant, as at step 2: a base beyond the end of a copy
   and a base that a copy leaves ambiguous each count as a difference.
4. **De novo clustering**, filter f, of the survivors at 98.7% identity, the species clustering
   threshold of Yarza et al. (2014). It groups the survivors for the report and withdraws none.

## Versions

- The environment `ltdb_classifier` holds Unassigner 1.1.0 and vsearch 2.31.0. `LTDB_CLASSIFIER_ENVS` names it where it
  has another name.
- R 4.5.3 with `dada2` 1.38.0 is in an environment named `dada2`. `LTDB_DADA2_ENVS` names it where it has another
  name, and `classify_amplicons.sh --rscript <path>` runs the R at that path.
- SILVA SSU Ref NR99 v138.2 as a DADA2 training set comes from https://doi.org/10.5281/zenodo.14169026
  (md5 `1764e2a36b4500ccb1c7d5261948a414`, CC BY 4.0). `--silva-trainset` names it where it lies elsewhere.

The environments are looked for under `~/miniforge3`, `~/miniconda3`, the conda installation the shell runs, a micromamba
root (`$MAMBA_ROOT_PREFIX`) and `~/.conda`, in that order.

Every version is checked where the tool is called, so a run against another version stops. The SILVA file is checked by
md5, because another SILVA release returns other genus assignments. To move to a later one, change the expected md5 in
`pipeline/stage1_classify.R`, and check the genus calls of the type-strain sequences again.

## What the workflow reads

Every reference apart from the SILVA v138.2 training set resolves from this repository, and none is
an argument. Step 1 reads the training set from `~/databases/SILVA/`, or from the path
`--silva-trainset` gives, and stops unless its md5 matches the pin.

| Reference | Path | Built by |
|---|---|---|
| the 465 type-strain records | `outputs/classifier/db/unassigner_species.fasta` | `build_reference.py` |
| the species of each record | `outputs/classifier/canonical_species.tsv` | `build_reference.py` |
| further rrn copies (the multicopy set) | `refs/multicopy_rrn.fasta` | `pipeline/build_multicopy_reference.py` |
| conspecifics (filter d) | `outputs/classifier/validation/family_conspecifics.fasta` | `build_conspecifics.py` |
| per-region fallback inserts | `outputs/v1.2.0/regions/fallback/` | `src/fallback.py`, in the release build |
| the abstaining type strains | `outputs/v1.2.0/tables/database_ledger.csv` | `src/emit.py`, in the release build |
| where trimragged placed each record's primer sites | `outputs/classifier/regions/<REGION>_{fwd,rev}_stats.tsv` | `extract_region.py` |

## Regenerating the references

The release ships all of them, so a user classifying amplicons needs none of this. After a live build of the
database ([`BUILDING.md`](../BUILDING.md), section 3), one command brings the workflow to it, in under a
minute:

```bash
conda activate ltdb_classifier
bash workflow/build_references.sh <date>      # the folder of outputs/ that the live build wrote
```

From then on `classify_amplicons.sh` reads that release. `outputs/classifier/release.txt` holds its name, and is
written last. Without it the workflow stops, so a rebuild that did not finish is never used.
`git checkout outputs/classifier workflow/refs` leads back to the release.

**The reference** is written by `build_reference.py` from the database release, in the forms Unassigner and DADA2
read.

**The multicopy set** is the further 16S rRNA gene copies of the type genomes, which
`pipeline/build_multicopy_reference.py` extracts from the release's operon table. It leaves out the
genomes the build set aside (`--quarantine`, the release's `qc_contaminated_genomes.csv`) and writes each
locus once, as PGAP gives it, or as barrnap does where PGAP gives none or marks it as cut off. Step 3 uses it to withdraw a variant
that matches a further rrn copy of a type genome.

**The conspecific set** is 10,274 16S rRNA gene sequences of genomes with at least 95% ANI to a type genome. Step
3 withdraws a variant that matches one, because it belongs to a described species. The set does not change with
the database release. It is the set of v1.1.0, which a search of July 2026 selected by ANI and never by 16S
similarity, without 55 copies in which the assembly put an error into the gene. `build_conspecifics.py` says how
these are found, `outputs/classifier/validation/conspecifics_left_out.tsv` lists them, and each header gives the
species and the genome.

**The per-region fallback inserts** are part of the database release (`src/fallback.py`). They serve the type
strains that carry no eligible full-length sequence. [`BUILDING.md`](../BUILDING.md#the-per-region-fallback-set)
says where they come from.

## What it writes

Tables. Figures are built elsewhere from these.

| File | Holds |
|---|---|
| `rank_calls/feature_rank_calls.tsv` | one row per variant of the family: its rank, the species it fits, and, where it fits none, the identity to the closest type strain |
| `rank_calls/rank_outcome_summary.tsv` | the totals |
| `rank_calls/rank_outcome_by_region.tsv` | the same, per amplicon region |
| `run/stage1_all.tsv` | the family verdict and genus call per variant |
| `run/stage2/stage2_summary.tsv` | the compatible set per variant |
| `run/stage3/stage3_fate.tsv` | the cascade fate per variant |
| `chimera/chimera_calls.tsv` | the chimera screen's verdict per variant, with `--seqtab` |
| `run/queries.fasta`, `run/feat_region.tsv` | the sequences and their region as the steps read them |

Each step's counts partition what reached it, and the pipeline asserts that rather than assuming it.

## Reading the result

`outcome` in `feature_rank_calls.tsv` takes one of eight values.

| Value | Means |
|---|---|
| `species` | one species, named |
| `genus` | several species within one genus |
| `family` | several species spanning genera |
| `undescribed_species` | a candidate undescribed species-level unit, compatible with no described species and at or above the 94.5% genus boundary |
| `undescribed_genus` | a candidate undescribed genus-level unit, compatible with no described species and between the 86.5% family and 94.5% genus boundaries |
| `excluded_overshoot` | compatible with no described species, yet at or above the 98.65% species boundary |
| `excluded_not_family` | below the 86.5% family boundary, a backstop against a step 1 false admission |
| `removed_artefact` | withdrawn by a named filter at step 3, which `artefact_class` names |

A candidate is a target for isolation and re-sequencing. Recover the full-length 16S rRNA gene from
an isolate, then rest the species claim on whole-genome relatedness indices against the nearest
type strains.

The `flag` column of `stage3_fate.tsv` reads `flag_low_identity` for a candidate whose best identity
to a type strain is below the low-identity flag threshold (92% by default). The flag marks a candidate for inspection, and its 92% threshold is
a different quantity from the 86.5% family boundary.

`evidence` names the references a row's species names came from, joined by `+` where there are
several.

| Value | Names from |
|---|---|
| `type_strain_reference` | step 2, against the type-strain records |
| `region_fallback_insert` | step 3, a match to a fallback insert of an abstaining type strain |
| `region_rrn_copy_insert` | step 3, a match to the region insert cut from an rrn copy of an abstaining type strain's type genome |

A compatible set that gains a fallback name reads `type_strain_reference+region_fallback_insert`.
A row without species names reads `type_strain_reference`.

Six further columns record what step 3 did to each variant.

| Column | Holds |
|---|---|
| `artefact_class` | `chimera`, `multicopy_rrn` or `conspecific` for a withdrawn variant |
| `chimera_samples_present`, `chimera_samples_called`, `chimera_samples_borderline` | how many samples the variant occurs in, how many called it chimeric, and how many returned a borderline verdict, which counts as not chimeric, or `not_applied` without `--seqtab` |
| `fallback_screen` | `matched` or `no_match` where the variant's region carries fallback inserts, `no_fallback_for_region` where it carries none, and `not_applied` where the run was given no fallback directory |
| `abstaining_untested_at_region` | the type strains no outcome at this region can exclude (defined below) |

`abstaining_untested_at_region` lists the type strains for which the release holds no sequence that
yields the region's insert. These are the abstaining type strains with no fallback insert at the
region and no rrn copy in the multicopy set that yields one, and the type strains whose record
begins or ends inside the region's insert, judged by where trimragged placed its primer sites when
it cut the classifier's region files (`outputs/classifier/regions/`).

### The identity boundaries, and what each decides

Three boundaries govern step 4, all from full-length 16S and all applied here to a fragment, which is
a stated limitation. The per-region outcome profile is emitted alongside, so each region's
behaviour under the same rule is visible.

| Boundary | Source | Decides |
|---|---|---|
| 98.65% species | Kim et al. 2014, IJSEM 64:346-351 | an empty compatible set at or above it is a rule-out overshoot, and is excluded |
| 94.5% genus | Yarza et al. 2014, Nat Rev Microbiol 12:635-645 | a candidate undescribed species-level unit above it, a genus-level unit below |
| 86.5% family | Yarza et al. 2014, same table | a candidate undescribed genus-level unit above it, an exclusion below |

**Step 1 decides family membership, and no identity boundary overrides it.** 16S identity alone
cannot decide it in this family, because the within-family and sister-family distributions overlap almost
completely (`derive_family_bounds.py` in `article_v1.1.0/workflow/`), so no cut separates them. A query that
leaves the *Lactobacillaceae* lineage at any rank step 1 assigns leaves the workflow there. The
86.5% boundary applies only below that verdict, to a query with an empty compatible set, and it is
the same value the database build applies per copy to quarantine a contaminated genome.

## The scripts in this folder

`classify_amplicons.sh` runs `pipeline/read_input.py`, `pipeline/chimera_screen.py`, `pipeline/run_pipeline.sh` with its three step
scripts (`stage1_classify.R`, `stage2_ruleout.sh`, which runs `classify.py`, and `stage3_novelty.sh`), and
`classify_features_by_rank.py`.

`build_references.sh` runs `build_reference.py`, `pipeline/build_multicopy_reference.py` and `extract_region.py`.
`build_conspecifics.py` made the conspecific set of this release.

The method comparisons, the scoring, the sensitivity analyses, the genome search behind the conspecific set and
the two food studies of the article are in `article_v1.1.0/workflow/` and are not updated.

## Citing the tools

This workflow orchestrates published tools and introduces no classifier of its own. Cite them.

- Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP. 2016. DADA2: high-resolution
  sample inference from Illumina amplicon data. Nat Methods 13:581-583.
  https://doi.org/10.1038/nmeth.3869
- Tanes C, Tu V, Daniel S, Bittinger K. 2024. Unassigning bacterial species for microbiome studies.
  mSystems 9:e00515-24. https://doi.org/10.1128/msystems.00515-24
- Rognes T, Flouri T, Nichols B, Quince C, Mahé F. 2016. VSEARCH: a versatile open source tool for
  metagenomics. PeerJ 4:e2584. https://doi.org/10.7717/peerj.2584
- Quast C, Pruesse E, Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO. 2013. The SILVA
  ribosomal RNA gene database project: improved data processing and web-based tools. Nucleic Acids Res 41:D590-D596.
  https://doi.org/10.1093/nar/gks1219

The workflow also applies published methods without running their authors' programs: the primer
sequences in `src/primers.tsv`, the classifier `assignTaxonomy`
implements, the de novo chimera algorithm `vsearch --uchime_denovo` implements, the open-reference
reporting convention, and the identity boundaries above. Each is credited in section 4 of
`CITATIONS.md` at the repository root, against the file that applies it.

Licensing of each tool is in `THIRD_PARTY_LICENSES.md`, also at the repository root.
