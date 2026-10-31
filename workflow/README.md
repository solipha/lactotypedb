# LactoTypeDB amplicon workflow

Assigns each amplicon sequence variant the deepest taxonomic rank its own evidence supports, and
abstains above that rank.

```bash
bash workflow/env/build_env.sh
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/ \
    --seqtab counts.tsv
```

The result is `results/rank_calls/feature_rank_calls.tsv`, one reported rank per variant. The query
set is one representative sequence per variant, as a DADA2 denoising run emits.

`--seqtab` is the study's per-sample read counts, a tab-separated table with the columns `sample`,
`sequence` and `count` and one row per variant per sample it was observed in. Include every variant
the study observed, inside the family and outside it, because the parent of a chimera can belong to
any taxon in the sample. The screen stops if a query sequence is absent from the table. From a DADA2
sequence table `seqtab` (samples in rows), one way to write it:

```r
idx <- which(seqtab > 0, arr.ind = TRUE)
write.table(data.frame(sample = rownames(seqtab)[idx[, 1]], sequence = colnames(seqtab)[idx[, 2]],
                       count = seqtab[idx]), "counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

Without `--seqtab` the workflow runs, the chimera screen is not applied, and every output row records
that it was not. `--chimera-jobs` sets how many samples the screen tests at once (default 8). Any
other option is passed to `pipeline/run_pipeline.sh`, among them `--chunks`, `--threads-per-chunk`
and `--silva-trainset`.

## The four steps

| Step | What runs | Decides |
|---|---|---|
| 1. Family and genus | `dada2::assignTaxonomy` against SILVA v138.2 | whether the variant belongs to the *Lactobacillaceae* |
| 2. Species rule-out | `unassign --type_strain_fasta` against LactoTypeDB | which of the family's species the variant cannot be told apart from |
| 3. Artefact cascade | a per-sample de novo chimera screen and a fallback search over every in-family variant, then ordered `vsearch` searches of the empty sets, then de novo clustering | whether a variant is a chimera, and whether an empty compatible set is a candidate or an artefact |
| 4. Reported rank | the reporting rule, applied to the output of steps 2 and 3 | the deepest rank the evidence supports |

Step 3 applies a chimera screen and ordered filters, and step 4 applies the reporting rule. Species
names come from the reference given to step 2 and, for five of the seven abstaining type strains,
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
   **conspecifics**, filter d.
4. **De novo clustering**, filter f, of the survivors at 98.7% identity, the species clustering
   threshold of Yarza et al. (2014).

## Requirements

`bash workflow/env/build_env.sh` builds the conda environment from `env/environment.yml` and
installs the two patched tools. You supply separately:

- R 4.5.3 with `dada2` 1.38.0, in a conda environment named `dada2`, for example from
  `conda create -n dada2 -c conda-forge -c bioconda r-base=4.5.3 bioconductor-dada2=1.38.0`.
  `LTDB_DADA2_ENVS` names a `dada2` environment with another name, and
  `classify_amplicons.sh --rscript <path>` runs the R at that path, which must still report R 4.5.3
  and dada2 1.38.0.
- SILVA SSU Ref NR99 v138.2 as a DADA2 training set, at
  `~/databases/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz`, the path step 1 reads, or at the
  path `--silva-trainset` gives.

The steps search for the `ltdb_classifier` and `dada2` environments under `~/miniforge3`,
`~/miniconda3`, the conda installation the shell runs, a micromamba root (`$MAMBA_ROOT_PREFIX`) and
`~/.conda`, in that order.

Every version is checked where the tool is called, so a run against another version stops. The
SILVA file is checked by md5, because a step-1 call against a different SILVA release returns
different genus assignments from the same query set.

The genus step is therefore pinned to SILVA v138.2, and a later SILVA release changes no result
until the pin is changed. To move to a later release, change the expected md5 in
`pipeline/stage1_classify.R` deliberately. Before relying on the new release, re-score genus
recovery on the 460 type-strain sequences, or check each genus call against LPSN. The species step
needs neither, because LactoTypeDB is rebuilt from LPSN.

`ENV_NAME` and `TOOLS_DIR` override where the environment and the tool checkouts go.

## The two patched tools

Neither is a conda package, so `build_env.sh` clones each at a pinned commit and applies a patch.

| | unassigner | stackebrandtcurves |
|---|---|---|
| version | 1.1.1, commit `8963713993c35341dbaaacdfa49fc4e8936e5c5f` | commit `7f34e19b68d63a3f5f9dbf3e0fe8ba893bafb0ce`, no tags exist |
| upstream | [PennChopMicrobiomeProgram/unassigner](https://github.com/PennChopMicrobiomeProgram/unassigner) | [kylebittinger/stackebrandtcurves](https://github.com/kylebittinger/stackebrandtcurves) |
| patch | `patches/unassigner_1.1.1_installed.patch` | `patches/stackebrandtcurves_installed.patch` |
| patched files | `align.py`, `mismatch_db.py` | `application.py`, `refseq.py` |

Upstream 1.1.1 reads a malformed alignment row as sound at every call site that does not crash on
it. The rows are malformed by vsearch 2.30.1, upstream regression #618, which vsearch fixed in
2.30.5. This build pins vsearch 2.31.0, so the condition the patch guards against does not arise
here. `validation/guard_unassigner_patch_inert.py` runs the pristine and the patched build over the
460 type-strain sequences and over the 460 V3-V4 fragments and requires the two output tables to be
byte-identical, which they are. The patch is a guard that does not fire under the pinned vsearch,
kept because a run under an older one needs it.

A bare "Unassigner 1.1.1" therefore does not identify the installed bytes, which is what
`tool_bytes.tsv` pins, and it does identify the results, because the two builds return the same
table. 1.1.1 is the latest tagged release and the one a citation can name. `main` renames
trimragged's flags, which `extract_region.py` passes, and moves to a layout the patches are not cut
against.

The patch repairs `align.py`, which is the call site step 2 runs through. Its `mismatch_db.py`
hunks add `_realign_hit` and the lookups that feed it, and `find_mismathes` does not call them, so
`count_mismatches` still reads vsearch's rows directly. That path serves the variable-rate estimator
alone, which `unified_score.py` drops and `stage2_ruleout.sh` never requests.
`build_mismatch_db.py` records what follows for anyone rebuilding that file.

Each patch carries its own modification notice above the diff, naming the upstream project, the
base commit, the date of change and the licence the patch travels under. `git apply` skips that
preamble, so it does not reach the patched bytes, and `--selftest` demonstrates it.

`stackebrandtcurves` publishes no tags, so the commit is the version and a citation must quote the
hash.

**A clean `rc=0` from `patch` does not identify the build.** `patches/` also holds two superseded
`*_lactotypedb.patch` files. Both apply with `rc=0` and neither reproduces the validated build. They
are kept as the known-FAIL fixtures for `build_env.sh --selftest` and must not be applied.

`env/tool_bytes.tsv` is the one definition of the bytes that identify each build: a sha256 per
patched file, plus one unmodified file per tool as a control. `build_env.sh` verifies against it
after patching and refuses to finish on any mismatch, and `pipeline/stage2_ruleout.sh` verifies
again at run time and refuses to classify. `bash workflow/env/build_env.sh --selftest` shows that
check passing on the authoritative patches and failing on the superseded ones.

## What the workflow reads

Every reference apart from the SILVA v138.2 training set resolves from this repository, and none is
an argument. Step 1 reads the training set from `~/databases/SILVA/`, or from the path
`--silva-trainset` gives, and stops unless its md5 matches the pin.

| Reference | Path | Built by |
|---|---|---|
| the 460 type-strain records | `outputs/classifier/db/unassigner_species.fasta` | `build_reference.py` |
| the canonical species roster | `outputs/classifier/canonical_species.tsv` | `build_canonical_species.py` |
| further rrn copies (the multicopy set) | `refs/multicopy_rrn.fasta` | `pipeline/build_multicopy_reference.py` |
| conspecifics (filter d) | `outputs/classifier/validation/family_conspecifics.fasta` | `build_conspecifics.py` |
| per-region fallback inserts | `outputs/v1.1.0/regions/fallback/` | `src/fallback.py`, in the release build |
| the abstaining type strains | `outputs/v1.1.0/tables/database_ledger.csv` | `src/emit.py`, in the release build |
| where trimragged placed each record's primer sites | `outputs/classifier/regions/<REGION>_{fwd,rev}_stats.tsv` | `extract_region.py` |

`refs/collapse_groups_*.tsv` also ships. It is read by `attribution.py`, which the worked example
under `case_food/` imports, and not by the four steps.

## Regenerating the references

The release ships all of them, so a user classifying amplicons needs none of this. Rebuild them when
the database is refreshed against current nomenclature.

**The reference and the roster** come from the release build. Run `bash src/run.sh pipeline frozen`
to rebuild LactoTypeDB, then `build_reference.py` and `build_canonical_species.py` to cut the
classifier-format copies.

**The multicopy set** is 1,162 16S rRNA gene copies from 652 type genomes, which
`pipeline/build_multicopy_reference.py` extracts from the release's operon table. It leaves out the
seven genomes the build quarantined as contaminated (`--quarantine`, the release's
`qc_contaminated_genomes.csv`) and writes each locus once, taking the PGAP call where PGAP and
barrnap both called it. Step 3 uses it to withdraw a variant that matches a further rrn copy of a
type genome.

**The conspecific set** is 16S rRNA gene sequences from assemblies that returned at least 95%
whole-genome average nucleotide identity to a representative type genome. Filter d reads all of
them, type material included, because a variant matching any of them is a sequence of a described
species. `build_conspecifics.py` selects the set from a `stackebrandtcurves` campaign, which
searches a RefSeq 16S database for each seed genome's neighbours and computes genome-to-genome
identity. Membership is decided by that identity and never by 16S similarity, because selecting on
16S would bias the false-novelty test the set exists for. `filter_seeds.py` removes any
contamination-quarantined genome from the seed roster first.

The false-novelty test scores the sequences
`outputs/classifier/validation/conspecific_benchmark.tsv` marks `benchmark=yes`, those from
assemblies that are neither type material nor quarantined, each labelled with the species of the
type genome closest to its assembly by ANI. Every copy of one assembly takes that species, whichever
seeds' searches returned the copy. A call of exactly one species counts as resolved where it names
any species whose type genome lies within 95% ANI of the assembly (the table's `species_within_95`),
and `sensitivity_ani_bound.py` also scores the closest species alone.
`sensitivity_unsearched_seeds.py` repeats the campaign with a relaxed query for the 107 seed genomes
whose 16S search never ran, scores the sequences it admits under the benchmark's scoring rules, and
writes the five `outputs/classifier/validation/unsearched_seeds_*` files.

**The per-region fallback inserts** rescue the type strains that carry no eligible full-length
sequence. A name abstains from the reference where neither its type genomes nor its deposited 16S
records yield an eligible sequence. An eligible genome copy is complete, unambiguous, at least 1,400
nt and passes ribotyper, and comes from a type genome that passes the CheckM admission check and is
not quarantined. An eligible deposited record reaches 1,400 nt with at most 1% ambiguous bases and
reaches the 86.5% family boundary. `src/fallback.py` cuts a primer-flanked insert for those names
from a sub-full-length locus in the type genome, or from a deposited record the build rejected, and
screens each for family coherence by the rule the reference uses. Step 3 searches every in-family
variant against them. A matching variant with an empty compatible set is returned to step 4 as that
species, and a matching variant with a non-empty set gains that species.

**The collapse groups** are the connected components of the reciprocal rule-out graph at a region,
derived by `pipeline/derive_collapse_groups.sh` classifying the reference against itself. They say
whether a neighbourhood pins one genus, which is the rule `attribution.py` applies. They are
region-specific. `collapse_groups_V4.tsv` is mis-specified for a query set sequenced at V3-V4. The
file is selected by the query set's region, because a V4 group table applied to V3-V4 calls a genus
the V3-V4 evidence does not support.

## What it writes

Tables. Figures are built elsewhere from these.

| File | Holds |
|---|---|
| `rank_calls/feature_rank_calls.tsv` | one reported rank per variant, with its compatible set and identity |
| `rank_calls/rank_outcome_summary.tsv` | the totals |
| `rank_calls/rank_outcome_by_region.tsv` | the same, per amplicon region |
| `run/stage1_all.tsv` | the family verdict and genus call per variant |
| `run/stage2/stage2_summary.tsv` | the compatible set per variant |
| `run/stage3/stage3_fate.tsv` | the cascade fate per variant |
| `run/stage3/nearest_type_strain.tsv` | the nearest described type strain of every candidate |
| `chimera/chimera_calls.tsv` | the chimera screen's verdict per variant, with `--seqtab` |
| `feat_region.tsv` | the amplicon region of every variant, which steps 3 and 4 read |

Each step's counts partition what reached it, and the pipeline asserts that rather than assuming it.
`stage2_ruleout.sh` also writes `unassigner_bytes.tsv` beside the results, recording the tool bytes
that run actually used.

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

The names below differ from those of release v1.0.0, whose scripts read only the old names:

| v1.0.0 name | Name now | Where |
|---|---|---|
| `novel_species`, `novel_genus` | `undescribed_species`, `undescribed_genus` | `outcome` of `feature_rank_calls.tsv` and the outcome tables |
| `not_novel_overshoot` | `excluded_overshoot` | the same |
| `novel_candidate_clustered`, `novel_candidate_unclustered` | `candidate_clustered`, `candidate_unclustered` | `fate` of `run/stage3/stage3_fate.tsv` |
| `removed_nontype_conspecific` | `removed_conspecific` | the same. The conspecific set holds type-material sequences too |
| `removed_borderline_chimera` | none, because a borderline verdict counts as not chimeric | the same |
| `uchime_denovo_2nd_pass` | `uchime_denovo_per_sample_majority` | `detail` of a `removed_chimera` row of `run/stage3/stage3_fate.tsv` |
| `flag_below_family_floor` | `flag_low_identity` | `flag` of `run/stage3/stage3_fate.tsv` |
| `novel_candidates_in` | `candidates_in` | `run/stage3/stage3.provenance.tsv` |
| `<locus>\|<accession>` | `<method>:<locus>\|<accession>` | record names of `refs/multicopy_rrn.fasta` |
| `FAMILY_FLOOR` | `FAMILY_BOUNDARY`, defined once in `src/version.py` | `classify_features_by_rank.py` and `src/emit.py` |
| `YARZA_FAMILY_FLOOR` | `version.FAMILY_BOUNDARY` | `src/qc_16s_coherence.py` |
| `--floor` | `--family-boundary` | `src/qc_16s_coherence.py` |
| `--floor-flag` | `--low-identity-flag` | `pipeline/stage3_novelty.sh` |
| `floor_identity.tsv` | `type_strain_identity.tsv` | `run/stage3/` |
| `family_floor_pct`, `_origin`, `_role` | `family_boundary_pct`, `_origin`, `_role` | `rank_calls/rank_calls.provenance.tsv` |
| `family_floor_unmeasured` | `type_strain_identity_unmeasured`, `not_run` where step 3 ran without `--typestrains` | `run/stage3/stage3.provenance.tsv` |
| `filter_a_borderline_removed`, `filter_a_strand_support` | none | `run/stage3/stage3.provenance.tsv` |

The `flag` column of `stage3_fate.tsv` reads `flag_low_identity` for a candidate whose best identity
to a type strain is below the low-identity flag threshold (92% by default). Release v1.0.0 wrote
`flag_below_family_floor` there. The flag marks a candidate for inspection, and its 92% threshold is
a different quantity from the 86.5% family boundary.

`evidence` names the references a row's species names came from, joined by `+` where there are
several.

| Value | Names from |
|---|---|
| `type_strain_reference` | step 2, against the 460 type-strain records |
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
cannot decide it in this family. `derive_family_bounds.py` measures the within-family and
sister-family distributions overlapping almost completely, so no cut separates them. A query that
leaves the *Lactobacillaceae* lineage at any rank step 1 assigns leaves the workflow there. The
86.5% boundary applies only below that verdict, to a query with an empty compatible set, and it is
the same value the database build applies per copy to quarantine a contaminated genome.

## Worked examples

`case_food/` runs the four steps on one published food amplicon study, Poirier et al. (2023), a
longitudinal survey of two fresh meat production lines held in FoodMicrobionet as study ST283 and in
the Sequence Read Archive under SRP186244. It is the worked example the article reports.
`case_parente/` re-examines the published food record at family scope. Both carry their code and a
README giving the order to run it in. Their derived tables are regenerable from that code and are
not shipped.

## What else is in this directory

The four steps and the reference builders above are what a user classifying amplicons runs.
`classify_amplicons.sh` runs `pipeline/chimera_screen.py`, `pipeline/run_pipeline.sh` with its three
step scripts (`stage1_classify.R`, `stage2_ruleout.sh`, which runs `classify.py`, and
`stage3_novelty.sh`), and `classify_features_by_rank.py`. These import `paths.py` and
`species_rank.py` and source `pipeline/repo_root.sh`. The rest is the evidence behind the method,
kept with the code so a user can re-run the analysis.

| Files | What they are |
|---|---|
| `derive_family_bounds.py`, `derive_threshold.py` | where the identity boundaries this family does and does not support come from, measured rather than cited |
| `b3_*.R`, `b4_*`, `score_*.py`, `unified_score.py`, `rescore_resolution.py`, `run_matrix.sh`, `one_cell.sh`, `fn_*.sh` | the method comparison, each method and reference scored on the same query sets, one cell per configuration |
| `build_ltp_*`, `method_ltp_*.R`, `dada2_assign.R`, `build_dada2_reference.py`, `build_mismatch_db.py` | the alternative references and per-method inputs that comparison reads |
| `stackebrandt_build_db.py`, `run_stackebrandt_seeds.sh`, `filter_seeds.py` | the genome-to-genome campaign the conspecific set is selected from |
| `sensitivity_ani_bound.py`, `sensitivity_unsearched_seeds.py` | the sensitivity analyses of the conspecific benchmark: a stricter ANI bound, the closest species alone, and the 107 seed genomes whose 16S search never ran |
| `tanes_family_reproduction.py` | Unassigner's published family-scope numbers, reproduced from their own pipeline |
| `master_provenance.py`, `verify_provenance.py`, `verify_inputs.py`, `build_datasets.py`, `pipeline/verify_pipeline.py`, `run_460_selftest.sh` | every scored cell joined to the exact inputs that produced it, and the checks over that table |
| `classify.py`, `novelty.py`, `extract_region.py`, `species_rank.py`, `attribution.py`, `paths.py`, `clusters.tsv` | shared primitives the rest import, so a rule has one definition |

Several of these read data this repository does not redistribute, the Living Tree Project tables and
the companion study's code among them. Each names the environment variable that points at it and
stops with that instruction where it is unset.

`b3_idtaxa.R` and `method_ltp_idtaxa.R` score IDTAXA across the same query sets and regions as the
other methods. IDTAXA was scored and then removed from the configurations the article reports, a
scope decision taken after scoring. The code and its inputs ship so a user can re-run that
configuration.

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
  ribosomal RNA gene database project. Nucleic Acids Res 41:D590-D596.
  https://doi.org/10.1093/nar/gks1219

The workflow also applies published methods without running their authors' programs: the primer
sequences in `primers.tsv`, the species groups in `clusters.tsv`, the classifier `assignTaxonomy`
implements, the de novo chimera algorithm `vsearch --uchime_denovo` implements, the open-reference
reporting convention, and the identity boundaries above. Each is credited in section 4 of
`CITATIONS.md` at the repository root, against the file that applies it.

Licensing of each tool is in `THIRD_PARTY_LICENSES.md`, also at the repository root.
