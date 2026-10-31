# Changelog

A repository release is a tagged state of the code, the documentation and the database release the
repository holds. A database release is the content of `outputs/<version>/`, built from one dated
snapshot of LPSN and NCBI, and `src/version.py` names the one this repository carries.

## v1.1.0

Database release v1.1.0, built from the 2026-07-11 snapshot, supersedes v1.0.0, which was built from
the same snapshot. Its 460 sequences are byte-identical to those of v1.0.0, and so are 36 of its 44
files, counting `changelog_v1.1.0.csv`, which differs from `changelog_v1.0.0.csv` only in its name.
The other eight are the two type-genome ANI tables, `tables/fallback_pool.csv`,
`tables/database_universe_counts.csv`, `deliverables_summary.csv`, `regions/README.md`, the workbook
and `RUN.json`, and "Bug fixes" gives each change. With the deposited genome archive, in the locked
environment, `bash src/run.sh pipeline frozen 2026-07-11` rebuilds every file of `outputs/v1.1.0/`
byte for byte. Release v1.0.0 is rebuilt from its own tag.

### Changes

- The amplicon workflow screens each sample of a study for chimeras, over every variant observed in
  that sample at its read count, with `vsearch --uchime_denovo` at its default parameters
  (`workflow/pipeline/chimera_screen.py`). A variant is withdrawn as chimeric where more than half
  of the samples it occurs in call it so, and a borderline verdict counts as not chimeric. The new
  option `--seqtab` of `workflow/classify_amplicons.sh` supplies the per-sample read counts. Without
  it the screen is skipped, and every output row records the skip. `--chimera-jobs` sets how many
  samples the screen tests at once.
- Every in-family variant is searched against the per-region fallback set, which holds inserts for
  five of the seven abstaining type strains, before the other artefact filters. A matched name joins
  the variant's compatible set, and the reporting rule then applies as to any other set. An
  abstaining type strain with no insert at a region is searched there through the region inserts the
  fallback set's primer rule cuts from its type genome's rrn copies in the multicopy set, and a name
  matched that way carries the `evidence` value `region_rrn_copy_insert`.
- `feature_rank_calls.tsv` gains six columns: `artefact_class`, `chimera_samples_present`,
  `chimera_samples_called`, `chimera_samples_borderline`, `fallback_screen` and
  `abstaining_untested_at_region`. `stage3_fate.tsv` gains `fallback_screen` and
  `abstaining_untested_at_region`, which names the type strains for which the release holds no
  sequence that yields the variant's region insert: the abstaining type strains with no fallback
  insert there and no rrn copy that yields one, and the type strains whose record begins or ends
  inside the region's insert, by where trimragged placed its primer sites when it cut the
  classifier's region files.
- Output values renamed: `novel_species` and `novel_genus` to `undescribed_species` and
  `undescribed_genus` (label "candidate undescribed"), `not_novel_overshoot` to
  `excluded_overshoot`, `novel_candidate_*` to `candidate_*`, `removed_nontype_conspecific` to
  `removed_conspecific`, and the multicopy record names to `<method>:<locus>|<accession>`. The step
  3 flag for a candidate below 92% identity to the nearest type strain is renamed from
  `flag_below_family_floor` to `flag_low_identity`. Step 3 no longer writes the fate
  `removed_borderline_chimera`, because a borderline verdict counts as not chimeric.
  `workflow/README.md` lists every name that differs from v1.0.0. The v1.0.0 code reads only the old
  names.
- Options renamed: `--floor` of `src/qc_16s_coherence.py` to `--family-boundary`, and
  `--floor-flag` of `workflow/pipeline/stage3_novelty.sh` to `--low-identity-flag`. Step 3 writes
  `type_strain_identity.tsv` in place of `floor_identity.tsv`.
- The multicopy rrn set leaves out the seven quarantined genomes and writes each locus once.
- `workflow/classify_amplicons.sh` stops on `--chimera-calls` and `--featregion`, which it sets from
  `--seqtab` and `--region`, so steps 3 and 4 read the same files.
  `workflow/pipeline/run_pipeline.sh` takes `--silva-trainset` for the training set of step 1.
- The steps find their conda environments under the installation of the conda the shell runs, a
  micromamba root and `~/.conda`, as well as `~/miniforge3` and `~/miniconda3`, through one lookup.
- The conspecific benchmark (`outputs/classifier/validation/conspecific_benchmark.tsv`) labels each
  non-type conspecific sequence with the species of the type genome closest to its assembly by ANI,
  over every seed genome of the assembly's genus (the type genomes whose 16S copies the search
  campaign used as queries), and marks the sequences of type-material and quarantined assemblies as
  outside the benchmark. `outputs/classifier/validation/benchmark_ani_pairs.tsv` holds the 1,734
  pairs at ANI >= 95% that the search campaign never computed. The scorers read the benchmark and
  read every called name as the correct name the release's synonyms table gives it. A call of
  exactly one species counts as resolved where it names any species whose type genome lies within
  95% ANI of the sequence's assembly, and `workflow/sensitivity_ani_bound.py` also scores the
  closest species alone.
- `workflow/sensitivity_unsearched_seeds.py` measures the effect of the 107 seed genomes whose 16S
  search never ran. It searches the campaign's 16S database at 97% identity from each such seed's
  LactoTypeDB record, or from an abstaining type strain's longest genome copy, admits the assemblies
  within 95% ANI of the seed that the conspecific set lacks, labels each with the closest type
  genome of its genus, and scores their 16S sequences with Unassigner at its default settings (the
  hard 0.975 threshold at the constant rate) against LactoTypeDB alone and substituted into the
  Living Tree Project release LTP 08_2023, at full length and every region, and against the stock
  LTP 08_2023 at full length, under both scoring rules (any species within 95% ANI, and the closest
  type genome's species alone). A control repeats the search from the 321 seeds the campaign
  searched. The script writes five files under `outputs/classifier/validation/` and runs only when
  started by hand.
- `workflow/case_food/` holds the scripts of the article's supplementary analyses, and
  `workflow/case_food/bin/export_seqtab.R` writes the study's count and taxonomy tables.
- `setup_external_tools.sh` runs one setup at a time and keeps an install that reports the pinned
  version. The database build works in a scratch folder of its own for each run, so two builds
  can run on one computer.
- `README.md` section 2 gives the commands that check a rebuild against a copy of the deposited
  release, and `validation/guard_reproduce.py` compares a rebuilt release with that copy record by
  record.

### Bug fixes

- The v1.0.0 workflow, run as documented, tested for chimeras only among the variants step 2 left
  with no compatible species, without read counts, so each carried an abundance of 1. The test
  needs a parent at least twice as abundant as the variant it tests, and the abundant parents were
  outside its input, so it called no variant chimeric, and chimeras reached the candidate
  undescribed units and the named variants. Re-run a v1.0.0 result with v1.1.0 and `--seqtab`.
- The v1.0.0 fallback screen ran last and on empty sets only. A variant compatible with a sibling
  species never reached it, and filter c, which ran before it, withdrew as a further rrn copy a
  variant matching an insert cut from an abstaining type strain's own type genome, which the v1.0.0
  multicopy set held for *Weissella uvarum* and *Ligilactobacillus hohenheimensis*.
- The two type-genome ANI tables pair only the admitted, non-quarantined type genomes the build
  stages. In v1.0.0 they paired the CheckM-rejected genomes too, so they depended on the genome
  archive and a rebuild that downloaded its genomes could not reproduce them.
- `tables/fallback_pool.csv` gives each LPSN-sourced candidate whose sequence the build holds the
  reason `tables/database_ledger.csv` records. v1.0.0 gave *Lactobacillus rogosae*, rejected on
  family coherence, a full-length reason. `regions/README.md` states the rule the workflow applies.
  The workbook's quarantine note, and the definitions in `tables/database_universe_counts.csv` that
  the workbook's Counts sheet shows, no longer use capitals for emphasis or the word "floor".
  `deliverables_summary.csv` gives the abstention reason as "no eligible 16S in any tier".
- `sources.classify` tests an autonym fold onto a synonym of the correct name as homotypic or
  heterotypic, as it does an exact name. v1.0.0 kept such type material as a type genome. The
  heterotypic-synonym-name checks cover the autonym forms. No assembly of the 2026-07-11 snapshot
  takes that path.
- The build's invariant on the heterotypic-synonym-name rule required the rule to remove an
  assembly, so a live build stopped once NCBI re-filed the two assemblies it removes. Eight
  single-condition checks and probe records replace it, and a further check requires every
  non-type ledger row to carry its LPSN record.
- The staging step keeps a genome download only after it passes NCBI's md5 checksum, now required,
  and a full decompression, so a later run never reuses a download that failed either check.
- Step 3 writes its record on every exit and removes an earlier run's files before it starts, and
  step 4 stops where the record is absent. Step 2 reuses a batch only where its queries and the
  reference are unchanged. A run with `--from-stage1` records the path and sha256 of the step 1
  table it adopts, in place of a chunk count and thread count it did not use, and leaves out of
  `pipeline.provenance.tsv` any step 1 record an earlier run left in its folder.
  `workflow/pipeline/verify_pipeline.py` checks such a run's step 1 table against the recorded
  sha256 and reports its step 1 reference checks as not applicable.
- The workflow requires vsearch 2.31.0 exactly, from the one pin in `src/version.py`, where v1.0.0
  accepted any 2.31.x. The R version check reads the versions the interpreter prints. No conda
  lookup searches a root folder when `HOME` is unset.
- `validation/run_all.sh` exits non-zero when `src/test_lib.py` or `src/checks.py --fail` fails, and
  `validation/guard_rhamnosus.py` takes the correct name of the two *rhamnosus* names from the
  snapshot, so it passes on snapshots where LPSN gives either one.
- `workflow/build_canonical_species.py`, `workflow/b4_score.py` and `workflow/verify_inputs.py` take
  their roots from `workflow/paths.py` and run from a clone. The tests remove their temporary
  folders.
- `src/ani_coherence.py` stops the build where fastANI fails for a type strain, where v1.0.0 wrote
  that strain's pairs as `fastani_error` and continued.
- `src/operons.py` removes its scratch folder when it exits, through `run_scratch` in `src/lib.py`,
  which `src/emit.py` also uses. v1.0.0 left the folder under `/tmp/ltdb_operons` (or
  `$LTDB_SCRATCH`).
- The 86.5% family boundary has one definition, in `src/version.py`, which `src/emit.py`,
  `src/qc_16s_coherence.py` and `workflow/classify_features_by_rank.py` read, and `src/test_lib.py`
  fails on a second one.
- `workflow/unified_score.py` names every input it lacks before it reads one, where v1.0.0 stopped
  with a `FileNotFoundError` at the first.

### Known limitations

- A fallback name joins a compatible set on a vsearch identity of 0.975, the identity of the step 2
  rule-out, not on Unassigner's model. The `evidence` column marks such names.
- `workflow/sensitivity_ani_bound.py`, `workflow/sensitivity_unsearched_seeds.py`, a rebuild of the
  conspecific benchmark and `validation/guard_conspecific_benchmark.py`'s recomputation of the
  closest seeds need the search campaign's output and the Living Tree Project releases, which this
  repository does not redistribute, and `workflow/unified_score.py` needs the classifiers' per-query
  outputs and `canonical_label_map.tsv`, which a clone lacks. Each names the inputs it lacks.
- The benchmark is built from the searches of the 321 seed genomes whose 16S search ran. The search
  of the other 107 never ran, because none of their 16S copies meets the campaign's rule (annotated
  complete at both ends, with no run of six or more N), so their species enter the benchmark only
  through other seeds' searches, which label 646 of its sequences with 7 of those type genomes. With
  the 1,830 sequences `workflow/sensitivity_unsearched_seeds.py` admits for them added, Unassigner's
  single-species calls are correct at 90.35 to 90.45% at V1-V2, 98.47% at V1-V3 and 98.94% or more
  at full length and every other region, with LactoTypeDB alone or substituted into LTP 08_2023.
  Adding them to the benchmark changes every number it gives.
- 53 of the 460 records begin inside the V1-V2 and V1-V3 inserts, by where trimragged placed the 8F
  site, and `abstaining_untested_at_region` lists these type strains at those regions. Every
  misassignment at V1-V2 and V1-V3 among the sequences of the 107 seed genomes whose 16S search
  never ran falls on such a species, called as a relative whose record holds the insert. Choosing
  for each type strain a record that spans every region changes the database.
- `workflow/sensitivity_unsearched_seeds.py` cuts its region queries by the release's primer rule
  (`src/fallback.py`), which yields an insert from 1,759 of the 1,830 sequences at V6, from all
  1,830 at V1-V3 and from all but one to five at the other seven regions, where the benchmark's
  region queries were cut by trimragged with its partial and alignment stages. With trimragged's cut
  the V1-V2 shares with the benchmark are 90.32 to 90.42%, and no other share moves.
- An abstaining type strain's rrn copy is searched at a region only where the release's primer rule
  finds both primer sites in it within one mismatch, and its insert is not held to the reference's
  length window that the fallback inserts pass. No copy of this release is affected.
- The control of `workflow/sensitivity_unsearched_seeds.py` stops with a `KeyError` traceback, not a
  named message, if the campaign's 16S database holds a record its accession map lacks.
- 875 benchmark assemblies, carrying 2,030 sequences, lie within 95% ANI of the type genomes of two
  or more species, 582 of them of *Lactiplantibacillus plantarum* and *Lactiplantibacillus
  argentoratensis*, and 132 of *Lactobacillus delbrueckii* and *Lactobacillus leichmannii*. The
  benchmark labels each with the closest, and the scorers count a call of any of them as resolved.
- `workflow/case_parente/extract_asvs.R` names the genus column of the variant table it writes
  `fmbn_genus_v138_1` whichever set of FoodMicrobionet objects it reads. The copy of that table used
  by the food-study worked example (`workflow/case_food/`) records the set in an `fmbn_release`
  column, which the script does not write.
- `MIN_16S_LEN` (1,400 nt) is defined twice, in `src/checks.py` and `src/operons.py`, so a change to
  one alone would let the check and the gate disagree. No output of this release is affected.
- `changelog_v1.1.0.csv` gives the abstention reason as "no usable 16S in any tier", and
  `deliverables_summary.csv` as "no eligible 16S in any tier". The changelog keeps the v1.0.0
  wording, so that it stays byte-identical to v1.0.0's.

## v1.0.0

Database release v1.0.0, built from the 2026-07-11 snapshot. The first release. It is deprecated,
and v1.1.0 supersedes it.
