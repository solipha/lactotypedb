# Zenodo deposit

What is on Zenodo for LactoTypeDB repository release v1.2.0, which carries database release
v1.2.0, what is in the GitHub repository, and why each artefact is where it is.

## DOI

Version DOI of v1.2.0: `10.5281/zenodo.25327210`. `CITATION.cff` carries it. Release v1.1.0, the release of
the published article, is deposited under `10.5281/zenodo.23830750` and stays as it is. Release v1.0.0
is deprecated and deposited under `10.5281/zenodo.20673517`. The
all-versions DOI, `10.5281/zenodo.20673516`, resolves to the latest version. Cite the version DOI to
pin this archive.

## On Zenodo

    lactotypedb-v1.2.0-source.tar.gz    the repository at v1.2.0: the current database in
                                        outputs/v1.2.0/, the build with the frozen source data it
                                        reads, the amplicon workflow, and article_v1.1.0/.
    lactotypedb-v1.2.0-genomes.tar.gz   the 742 genome assemblies the build stages, one file per
                                        assembly, as tables/staging.csv lists them (data/genomes/).
    README_REPRODUCE.md                 the offline reproduction procedure.
    lactotypedb-v1.1.0-scoring-table-corrected.tsv
                                        the scoring table of the article as Table S10 prints it.
    README_TABLE_S10.md                 which of its rows differ from the first deposit, and why.
    SHA256SUMS.txt                      sha256 of the two archives and the table.

This table is also in the source archive, with its README, in `article_v1.1.0/table_S10/`. The table as
first deposited stays in the Zenodo record of v1.1.0.

The genomes are deposited so that the rebuild runs offline and, in the locked environment,
reproduces every file byte for byte. A rebuild that downloads them from NCBI instead reproduces the
FASTA and every table except `tables/staging.csv`, which records the sha256 of each staged file, and
so also differs in `RUN.json` (section 2 of `BUILDING.md`). Every other input the build reads is in
the repository.

`RUN.json` in `outputs/v1.2.0/` records a sha256 for every file of the release other than the workbook
and itself, and for the source files `data/inputs/frozen/CURRENT.json` names. Each source's
`manifest.json` under `data/inputs/frozen/` records one for every file of that source.

## Counting the genome assemblies

`tables/type_genomes.csv` lists 842 assemblies of type strains. CheckM values place 100 of
them below the admission thresholds, and the build neither stages nor reads those. The archive holds the
other 742, the genome rows of `tables/staging.csv`, and each file matches the sha256 recorded there. The
other genomes of the family are listed in `genomes.csv` and are not deposited.

## The amplicon workflow

`workflow/` carries the four-step workflow that classifies amplicon sequence variants against this
database, and the code that regenerates every reference it reads. It is source, so it travels in
the source archive and needs no separate deposit. It calls dada2, Unassigner and vsearch as
external tools and redistributes none of them. The reader installs each with conda (`workflow/README.md`).

## What ships from `outputs/classifier/`

The files the amplicon workflow and its tests read.

`db/unassigner_species.fasta` holds the same 465 sequences as `outputs/v1.2.0/lactotypedb.fasta` under the
header Unassigner requires, `>accession<TAB>Genus species`, and `db/dada2_species_reference.fasta` under the
header DADA2 `assignSpecies` requires. `canonical_species.tsv` maps each accession to
its species, with subspecies folded to the species. `release.txt` names the database release they come from.

`validation/family_conspecifics.fasta` holds 10,274 16S sequences of genomes with at least 95% ANI to a type
genome, which step 3 screens against (filter d in `workflow/README.md`). Each header gives the species and the
genome. `validation/conspecifics_left_out.tsv` lists the 55 copies of v1.1.0 left out for an assembly error. The
benchmark of the article over this set is in `article_v1.1.0/table_S10/`.

`regions/` is the sequences cut to each region by trimragged, 27 files, three per region. Step 3 reads from
them which records do not span a region, and `src/test_fallback.py` compares the build's own cuts with them.

## The per-region fallback set

Six type strains carry no eligible full-length 16S rRNA gene sequence, so a variant from one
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

This build holds 44 candidates across the 6 abstaining strains, 40 passing the family-coherence screen the
reference itself uses, and 68 inserts admitted across the nine regions. That fills 38 of the 54
species-by-region cells, covering 5 of the 6 strains.

The set stays separate from the reference. The amplicon workflow searches every in-family variant
against the matching `fallback/<REGION>.fasta` before its other artefact filters (step 3 in
`workflow/README.md`), and `regions/README.md` states the same rule. Keep these files out of the
reference, because their members failed the reference's own admission thresholds and a region
insert is shorter than a full-length type-strain sequence. `fallback_never_in_reference` enforces
the separation on every build, and `BUILDING.md` describes how the amplicon workflow uses the files.

## Building the archives

`bash src/package_zenodo.sh` writes the source archive from everything git tracks. Member order,
ownership, permission bits and mtime are pinned and gzip is called with `-n`, so the archive is a
function of the repository content and two builds of the same content are byte-identical. The
script also names the two classifier-format reference files explicitly. Both are tracked, so naming
them adds nothing to the inclusion set. It is kept because the script exits non-zero when either
file is missing.

`bash src/package_genomes.sh` writes the genome archive from the genome rows of
`tables/staging.csv`, after checking each file against the sha256 recorded there. Its members are
sorted by name, with owner and group 0, pinned permission bits, a modification time of 2020-01-01
and gzip `-n`, so two runs over the same files write the same bytes.

## Also in the GitHub repository

The build pipeline (`src/`), the amplicon workflow (`workflow/`), the guards (`validation/`), the
deposited database (`outputs/v1.2.0/`) and the frozen source snapshot (`data/inputs/frozen/`) are
in both places: in the archive so the deposit reproduces offline on its own, and in the repository
so they can be read and diffed without downloading the Zenodo archives. The frozen snapshot ships
rather than being re-fetched, because LPSN and NCBI are live services whose responses move.

## Not in this deposit

Genome assemblies are on Zenodo rather than GitHub. SILVA is not redistributed. The genome search of July 2026
that the set of further genomes' 16S sequences comes from (19 GB) is in neither place.
