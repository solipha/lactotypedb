# Zenodo deposit

What is on Zenodo for LactoTypeDB repository release v1.1.0, which carries database release
v1.1.0, what is in the GitHub repository, and why each artefact is where it is.

## DOI

Version DOI of v1.1.0: `10.5281/zenodo.23830750`. `CITATION.cff` carries it. Release v1.1.0
supersedes release v1.0.0, which is deprecated and deposited under `10.5281/zenodo.20673517`. The
all-versions DOI, `10.5281/zenodo.20673516`, resolves to the latest version. Cite the version DOI to
pin this archive.

## On Zenodo

    lactotypedb-v1.1.0-source.tar.gz    the repository at v1.1.0: the build pipeline, the frozen
                                        source snapshot (LPSN, NCBI metadata, 16S, PGAP), the
                                        deposited outputs/v1.1.0/, the amplicon workflow under
                                        workflow/, and the classifier-format reference files.
    lactotypedb-v1.1.0-genomes.tar.gz   the 730 genome assemblies the build stages, one file per
                                        assembly, as tables/staging.csv lists them
                                        (data/genomes/).
    lactotypedb-v1.1.0-scoring-table.tsv  the 220 scored cells of the article's species-level
                                        classification benchmark, one row per combination of
                                        classifier, reference, configuration, region and query set,
                                        with the conspecific cells scored on the conspecific
                                        benchmark.
    README_SCORING_TABLE.md             the column keys, the four-category definition and the
                                        scoring rule of that table.
    README_REPRODUCE.md                 the offline reproduction procedure.
    SHA256SUMS.txt                      sha256 of the two archives and the scoring table.

The genomes are deposited so that the rebuild runs offline and, in the locked environment,
reproduces every file byte for byte. A rebuild that downloads them from NCBI instead reproduces the
FASTA and every table except `tables/staging.csv`, which records the sha256 of each staged file, and
so also differs in `RUN.json` (section 2 of `README.md`). Every other input the build reads is in
the repository.

`outputs/v1.1.0/` holds 44 files: the FASTA of 460 records, 19 tables, the 20 files of `regions/`
(the per-region fallback set and its candidate pool, the reference cut to the same regions, and
their README), `deliverables_summary.csv`, `changelog_v1.1.0.csv`, the workbook
`lactotypedb_v1.1.0.xlsx` and `RUN.json`. `RUN.json` records a sha256 for each of the 42 files other
than the workbook and itself, and for the six source files `data/inputs/frozen/CURRENT.json` names.
Each source's `manifest.json` under `data/inputs/frozen/` records one for every file of that source.

## Counting the genome assemblies

`tables/type_genomes.csv` lists 829 assemblies designated as type material, the number the article
reports. CheckM values place 99 of them below the admission thresholds, and the build neither
stages nor reads those 99. The archive holds the other 730, one file per assembly: 657 as `.fna`
and 73 as `.fna.gz`, which fastANI reads directly. They are the genome rows of `tables/staging.csv`,
and each file matches the sha256 recorded there. `tables/ani_type_genome_pairs.csv` pairs only
these admitted genomes outside the contamination quarantine, so a rebuild that downloads its
genomes computes the same pairs as one that reads the archive.

## The amplicon workflow

`workflow/` carries the four-step workflow that classifies amplicon sequence variants against this
database, and the code that regenerates every reference it reads. It is source, so it travels in
the source archive and needs no separate deposit. It calls dada2, Unassigner and vsearch as
external tools and redistributes none of them. The reader installs each, and `workflow/README.md`
gives the citations. `workflow/patches/` travels with it: four diffs against Unassigner and
stackebrandtcurves, which are modifications of GPL-2.0-or-later works rather than copies of them.
`THIRD_PARTY_LICENSES.md` states their licence position.

The derived tables of the two worked examples are in neither the repository nor the archive. Those
tables are regenerable from the code and large enough to dominate either. Anyone reproducing a worked
example runs the workflow.

`lactotypedb-v1.1.0-scoring-table.tsv` is deposited beside the archives rather than inside them. It
is a benchmark result rather than a build input, so a reader checking a reported number reads it
without extracting the source archive, and the deterministic build's byte-identity check does not
read it at all. The classifier that produced it is a separate project, and the table is the one
artefact of that project the article's Data availability statement names.

## What ships from `outputs/classifier/`

That directory belongs to the classifier, a separate project. Four things ship from it because a
reader cannot run the workflow or its tests without them, and so do the five files of one
sensitivity analysis. The rest is that project's scratch and stays out.

`db/unassigner_species.fasta` is the step-2 reference the article names. It holds the same 460
records and the same 454 distinct sequences as `outputs/v1.1.0/lactotypedb.fasta`, verified on the
bytes. Only the header differs. The release carries pipe-delimited metadata
(`>Genus species|lpsn=...|acc=...`), and Unassigner requires `>accession<TAB>Genus species`. The
two files are one sequence set in two header conventions.

`canonical_species.tsv` maps each of the 460 accessions to its canonical species binomial, which is
what folds them to 434 species and applies the disclosed *rhamnosus* rename.

`validation/family_conspecifics.fasta` is the conspecific set that step 3 screens against (filter d
in `workflow/README.md`), type material included. `validation/conspecific_benchmark.tsv` describes
the same sequences and marks the non-type ones the false-novelty test scores, each with the species
of the type genome closest to its assembly. `validation/benchmark_ani_pairs.tsv` holds every further
pair at ANI >= 95% between a benchmark assembly and a type genome of its genus, the pairs the type
genomes' own 16S searches did not compute, and so completes the ANI values that choice reads.
`workflow/build_conspecifics.py` derives the benchmark from the two.

The five `validation/unsearched_seeds_*` files are a sensitivity analysis of the conspecific
benchmark for the 107 type genomes whose 16S search never ran, written by
`workflow/sensitivity_unsearched_seeds.py`: the roster of seed genomes (the type genomes whose 16S
copies the search campaign used as queries) with the query each was given and, for the seed genomes
the campaign searched, how many of their conspecific sequences the relaxed search returns
(`_roster.tsv`), the 16S sequences the relaxed search from the 107 seed genomes admits
(`_conspecifics.fasta`), each with its assembly, closest type genome and species within 95% ANI
(`_conspecifics.tsv`), the type genome and assembly pairs at ANI >= 95% those labels are taken over
(`_ani_pairs.tsv`), and the Unassigner results per reference, region and scoring rule
(`_cells.tsv`). No step of the workflow reads them.

`regions/` is the trimragged output `src/test_fallback.py` compares its own extraction against, 27
files, three per region. Without it that comparison makes zero comparisons and the suite still
exits 0, so a missing directory produces the same exit status as a successful comparison.

## The per-region fallback set

Seven type strains carry no eligible full-length 16S rRNA gene sequence, so a variant from one
of those species matches nothing in the reference and would be reported as a candidate undescribed
unit. A complete primer-flanked insert often exists for them, and `src/fallback.py` deposits those
inserts.

    regions/fallback_pool.fasta       the candidate sequences.
    regions/reference/<REGION>.fasta  the deposited reference cut by the same rule, which is the
                                      comparison set and the source of each region's admission window.
    regions/fallback/<REGION>.fasta   the abstaining strains' inserts for that region.
    regions/README.md                 the extraction and admission rules, generated with the artefact.
    tables/fallback_pool.csv          one row per candidate, carrying why it was admitted or not.
    tables/fallback_regions.csv       one row per candidate-region.

This build holds 69 candidates across the 7 abstaining strains, 64 passing the family-coherence
screen the reference itself uses, and 57 inserts admitted across the nine regions. That fills 32 of
the 63 species-by-region cells, covering 5 of the 7 strains.

The set stays separate from the reference. The amplicon workflow searches every in-family variant
against the matching `fallback/<REGION>.fasta` before its other artefact filters (step 3 in
`workflow/README.md`), and `regions/README.md` states the same rule. Keep these files out of the
reference, because their members failed the reference's own admission thresholds and a region
insert is shorter than a full-length type-strain sequence. `fallback_never_in_reference` enforces
the separation on every build, and `README.md` describes how the amplicon workflow uses the files.

## Building the archives

`bash src/package_zenodo.sh` writes the source archive from everything git tracks. Member order,
ownership and mtime are pinned and gzip is called with `-n`, so the archive is a function of the
repository content and two builds of the same content are byte-identical. The script also names the
two classifier-format reference files explicitly. Both are tracked, so naming them adds nothing to
the inclusion set. It is kept because the script exits non-zero when either file is missing.

`bash src/package_genomes.sh` writes the genome archive from the genome rows of
`tables/staging.csv`, after checking each file against the sha256 recorded there. Its members are
sorted by name, with owner and group 0, a modification time of 2020-01-01 and gzip `-n`, so two
runs over the same files write the same bytes.

## Also in the GitHub repository

The build pipeline (`src/`), the amplicon workflow (`workflow/`), the guards (`validation/`), the
deposited database (`outputs/v1.1.0/`) and the frozen source snapshot (`data/inputs/frozen/`) are
in both places: in the archive so the deposit reproduces offline on its own, and in the repository
so they can be read and diffed without downloading the Zenodo archives. The frozen snapshot ships
rather than being re-fetched, because LPSN and NCBI are live services whose responses move.

## Not in this deposit

Genome assemblies are on Zenodo rather than GitHub. SILVA is not redistributed. The classifier's
working tree stays out of both, carrying derived tables and internal working notes. The
orchestrator it contains ships as `workflow/`, parameterised so a clone runs without editing.
