# LactoTypeDB amplicon workflow

Assigns each amplicon sequence variant the deepest taxonomic rank its own evidence supports, and
abstains above that rank.

```bash
bash workflow/env/build_env.sh
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/
```

The result is `results/rank_calls/feature_rank_calls.tsv`, one reported rank per variant. The query
set is one representative sequence per variant, as a DADA2 denoising run emits.

## The four steps

| Step | What runs | Decides |
|---|---|---|
| 1. Family and genus | `dada2::assignTaxonomy` against SILVA v138.2 | whether the variant belongs to the *Lactobacillaceae* |
| 2. Species rule-out | `unassign --type_strain_fasta` against LactoTypeDB | which of the family's species the variant cannot be told apart from |
| 3. Artefact cascade | ordered `vsearch` searches, then de novo clustering | whether an empty compatible set is a candidate or an artefact |
| 4. Reported rank | one rule over the output of steps 2 and 3 | the deepest rank the evidence supports |

Steps 3 and 4 run no classifier. Step 3 applies ordered filters and step 4 applies one rule, so the
only species-level reference in the workflow is the one step 2 is given.

Pairing a DADA2 taxonomic assignment with an Unassigner species rule-out follows Tanes et al.
(2024), who classified representative sequences with both. Steps 3 and 4 are introduced here.

A compatible set of one species is a species name. Several species within one genus name the genus.
Several genera name the family. An empty set goes to step 3.

## Requirements

`bash workflow/env/build_env.sh` builds the conda environment from `env/environment.yml` and
installs the two patched tools. You supply separately:

- R 4.5.3 with `dada2` 1.38.0
- SILVA SSU Ref NR99 v138.2 as a DADA2 training set, at
  `~/databases/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz` or passed with `--reference`

Every version is checked where the tool is called, so a run against another version stops. The
SILVA file is checked by md5, because a step-1 call against a different SILVA release returns
different genus assignments from the same query set.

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

Every reference resolves from this repository. None is an argument.

| Reference | Path | Built by |
|---|---|---|
| the 460 type-strain records | `outputs/classifier/db/unassigner_species.fasta` | `build_reference.py` |
| the canonical species roster | `outputs/classifier/canonical_species.tsv` | `build_canonical_species.py` |
| multi-copy operons | `refs/multicopy_rrn.fasta` | `pipeline/build_multicopy_reference.py` |
| non-type conspecifics | `outputs/classifier/validation/family_conspecifics.fasta` | `build_conspecifics.py` |
| per-region fallback inserts | `outputs/v1.0.0/regions/fallback/` | `src/fallback.py`, in the release build |

`refs/collapse_groups_*.tsv` also ships. It is read by `attribution.py`, which the worked example
under `case_food/` imports, and not by the four steps.

## Regenerating the references

The release ships all of them, so a user classifying amplicons needs none of this. Rebuild them when
the database is refreshed against current nomenclature.

**The reference and the roster** come from the release build. Run `bash src/run.sh pipeline frozen`
to rebuild LactoTypeDB, then `build_reference.py` and `build_canonical_species.py` to cut the
classifier-format copies.

**The multi-copy operon set** is every 16S rRNA gene copy of every representative type genome, which
`pipeline/build_multicopy_reference.py` extracts. Step 3 uses it to withdraw a variant that is a
second operon of a genome the reference already holds.

**The non-type conspecific set** is 16S rRNA gene sequences from assemblies that returned at least
95% whole-genome average nucleotide identity to a representative type genome.
`build_conspecifics.py` selects them from a `stackebrandtcurves` campaign, which searches a RefSeq
16S database for each seed genome's neighbours and computes genome-to-genome identity. Membership is
decided by that identity and never by 16S similarity, because selecting on 16S would bias the
false-novelty test the set exists for. `filter_seeds.py` removes any contamination-quarantined
genome from the seed roster first.

**The per-region fallback inserts** rescue the type strains that carry no full-length type-anchored
sequence. A name abstains from the reference where no eligible 16S rRNA gene copy was found, an
eligible copy being complete, unambiguous, at least 1,400 nt and passing ribotyper. `src/fallback.py`
cuts a primer-flanked insert for those names from a sub-full-length locus in the type genome, or from
a deposited record the full-length gate rejected, and screens each for family coherence by the rule
the reference uses. Step 3 tests an empty compatible set against them, so a variant matching an
abstaining name is returned to step 4 as that species rather than called novel.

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
| `novel_species` | compatible with none, within a named genus by identity |
| `novel_genus` | compatible with none, genus not resolvable by identity |
| `not_novel_overshoot` | compatible with none, yet at or above the species boundary |
| `excluded_not_family` | below the family floor, a backstop against a step 1 false admission |
| `removed_artefact` | withdrawn by a named filter at step 3 |

A candidate is a target for isolation and re-sequencing rather than a species record. Recover the
full-length 16S rRNA gene from an isolate, then rest the species claim on whole-genome relatedness
indices against the nearest type strains.

### The identity boundaries, and what each decides

Three boundaries govern step 4, all from full-length 16S and all applied here to a fragment, which is
a stated limitation. The per-region outcome profile is emitted alongside, so each region's
behaviour under the same rule is visible.

| Boundary | Source | Decides |
|---|---|---|
| 98.65% species | Kim et al. 2014, IJSEM 64:346-351 | an empty compatible set at or above it is a rule-out overshoot rather than novelty |
| 94.5% genus | Yarza et al. 2014, Nat Rev Microbiol 12:635-645 | candidate novel species above it, candidate novel genus below |
| 86.5% family | Yarza et al. 2014, same table | candidate novel genus above it, exclusion below |

**Step 1 decides family membership, and no identity threshold overrides it.** 16S identity alone
cannot decide it in this family. `derive_family_bounds.py` measures the within-family and
sister-family distributions overlapping almost completely, so no cut separates them. A query that leaves the *Lactobacillaceae*
lineage at any rank step 1 assigns leaves the workflow there. The 86.5% boundary applies only below
that verdict, to a query with an empty compatible set, and it is the same value the database build
applies per copy to quarantine a contaminated genome.

## Worked examples

`case_food/` runs the four steps on one published food amplicon study, Poirier et al. (2023), a
longitudinal survey of two fresh meat production lines held in FoodMicrobionet as study ST283 and in
the Sequence Read Archive under SRP186244. It is the worked example the article reports.
`case_parente/` re-examines the published food record at family scope. Both carry their code and a
README giving the order to run it in. Their derived tables are regenerable from that code and are
not shipped.

## What else is in this directory

The four steps and the reference builders above are what a user classifying amplicons runs.
`classify_amplicons.sh` executes fourteen of the files here. The rest is the evidence behind the
method, kept with the code so a user can re-run the analysis.

| Files | What they are |
|---|---|
| `derive_family_bounds.py`, `derive_threshold.py` | where the identity bounds this family does and does not support come from, measured rather than cited |
| `b3_*.R`, `b4_*`, `score_*.py`, `unified_score.py`, `rescore_resolution.py`, `run_matrix.sh`, `one_cell.sh`, `fn_*.sh` | the method comparison, each method and reference scored on the same query sets, one cell per configuration |
| `build_ltp_*`, `method_ltp_*.R`, `dada2_assign.R`, `build_dada2_reference.py`, `build_mismatch_db.py` | the alternative references and per-method inputs that comparison reads |
| `stackebrandt_build_db.py`, `run_stackebrandt_seeds.sh`, `filter_seeds.py` | the genome-to-genome campaign the non-type conspecific set is selected from |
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
implements, the open-reference reporting convention, and the identity boundaries above. Each is
credited in section 4 of `CITATIONS.md` at the repository root, against the file that applies it.

Licensing of each tool is in `THIRD_PARTY_LICENSES.md`, also at the repository root.
