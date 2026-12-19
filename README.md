# LactoTypeDB

[![DOI of all versions](https://zenodo.org/badge/DOI/10.5281/zenodo.20673516.svg)](https://doi.org/10.5281/zenodo.20673516)
[![tests](https://github.com/solipha/lactotypedb/actions/workflows/guards.yml/badge.svg)](https://github.com/solipha/lactotypedb/actions/workflows/guards.yml)

> **Release v1.2.0 updates the species list, the names and the genomes to 16 December 2026**, the day the LPSN and
> NCBI data were accessed. v1.1.0, the release of the published article, holds the data of 11 July 2026. New since
> then are four species, the names LPSN now gives as correct, and 2,694 more genome assemblies.
> [`CHANGELOG.md`](CHANGELOG.md) has the details.

> **Release v1.2.0 is archived on Zenodo** under the DOI
> [10.5281/zenodo.25327210](https://doi.org/10.5281/zenodo.25327210). The DOI of all versions,
> [10.5281/zenodo.20673516](https://doi.org/10.5281/zenodo.20673516), always leads to the newest version. The database files of
> [v1.2.0](https://github.com/solipha/lactotypedb/releases/tag/v1.2.0) and [v1.1.0](https://github.com/solipha/lactotypedb/releases/tag/v1.1.0) are also on their release pages here. The v1.2.0 files
> include the genome archive for an offline rebuild and the corrected scoring table of v1.1.0.

Every species and subspecies of the family *Lactobacillaceae* with a validly published, correct name: its
type strain, its 16S rRNA gene sequence, its type genome, and the other public genomes of the family with
their ANI. Names come from LPSN, and sequences and genomes from NCBI and the INSDC databases.

**Article (open access):** Oliphant SA, Gardner JM, Jiranek V, Sumby KM. [LactoTypeDB: a regenerable type-strain 16S rRNA gene
reference for species-level identification of the *Lactobacillaceae* in foods](https://doi.org/10.1016/j.ijfoodmicro.2026.112192).
*International Journal of Food Microbiology* 466 (2027) 112192.

**Authors:** [Scott A. Oliphant](https://orcid.org/0000-0001-5133-0198), [Jennifer M. Gardner](https://orcid.org/0000-0002-4215-955X),
[Vladimir Jiranek](https://orcid.org/0000-0002-9775-8963) and [Krista M. Sumby](https://orcid.org/0000-0002-1833-2025).
Questions and errors: [open an issue](https://github.com/solipha/lactotypedb/issues).

**Jump to:** [Which version do you need?](#which-version-do-you-need) | [Files to open first](#files-to-open-first) | [Which region tells the species apart?](#which-region-tells-the-species-apart) | [Reading the tables](#reading-the-tables) | [Amplicon data](#name-the-species-in-an-amplicon-data-set) | [Update the database yourself](#update-the-database-yourself) | [Cite and reuse](#cite-and-reuse) | [Funding](#funding) | [Declaration on generative AI](#declaration-of-generative-ai-and-ai-assisted-technologies-in-the-writing-process)

## Which version do you need?

| | **Current database** | **Version in the published article** |
|---|---|---|
| Use it for | your own research | checking or repeating the article |
| Release | **v1.2.0** | **v1.1.0** |
| LPSN, NCBI and INSDC data accessed | **16 December 2026** | **11 July 2026** |
| Released | 17 December 2026 | 31 October 2026 |
| Where | this page, [`outputs/v1.2.0/`](outputs/v1.2.0/) | [`article_v1.1.0/`](article_v1.1.0/README.md), [tag v1.1.0](https://github.com/solipha/lactotypedb/tree/v1.1.0) |
| DOI | [10.5281/zenodo.25327210](https://doi.org/10.5281/zenodo.25327210) | [10.5281/zenodo.23830750](https://doi.org/10.5281/zenodo.23830750) |
| Type strains / species | 471 / 445 | 467 / 441 |
| With a 16S sequence | 465 / 439 | 460 / 434 |

Since v1.1.0:

- **Species added (4):** *Lacticaseibacillus boliensis*, *Latilactobacillus parafuchuensis*, *Ligilactobacillus qiyongi*, *Ligilactobacillus zhujuni*
- **Species removed (0):** none
- **Species renamed (1):** *Lactobacillus rhamnosus* is now *Lacticaseibacillus rhamnosus*

[`CHANGELOG.md`](CHANGELOG.md#species-added-and-removed-since-v110) has the names and subspecies that changed as well.

**Everything outside `article_v1.1.0/` belongs to the current database.** The article is Oliphant et al.
(2027), *International Journal of Food Microbiology* [10.1016/j.ijfoodmicro.2026.112192](https://doi.org/10.1016/j.ijfoodmicro.2026.112192). What changed since then is in
[`CHANGELOG.md`](CHANGELOG.md).

## Files to open first

Download the repository with the green **Code** button, or with
`git clone --depth 1 https://github.com/solipha/lactotypedb.git`. The tables are CSV files and open in
Excel. Where your Excel writes numbers with a decimal comma, take the workbook. [`outputs/v1.2.0/README.md`](outputs/v1.2.0/README.md)
describes every column of the main tables.

| You want | Open |
|---|---|
| One row per type strain: name, synonyms, strain numbers, 16S accession and source, type genome, closest type strain with ANI | [`type_strains.csv`](outputs/v1.2.0/type_strains.csv) |
| The 16S sequences, also for BLAST and vsearch | [`lactotypedb.fasta`](outputs/v1.2.0/lactotypedb.fasta) |
| Every genome of the family at NCBI, with NCBI's ANI and coverage to its closest type genome | [`genomes.csv`](outputs/v1.2.0/genomes.csv) |
| How far each amplicon region tells a species from the others | [`species_by_region.csv`](outputs/v1.2.0/species_by_region.csv) |
| ANI and coverage between the type genomes | [`ani_between_type_strains.csv`](outputs/v1.2.0/tables/ani_between_type_strains.csv) |
| These tables in one Excel workbook | [`lactotypedb_v1.2.0.xlsx`](outputs/v1.2.0/lactotypedb_v1.2.0.xlsx) |
| The 16S sequences cut to a region (V1-V2 to V6) | [`regions/`](outputs/v1.2.0/regions/README.md) |
| The 16S sequences for DADA2 `assignSpecies` | [`dada2_species_reference.fasta`](outputs/classifier/db/dada2_species_reference.fasta) |
| The 16S sequences for Unassigner | [`unassigner_species.fasta`](outputs/classifier/db/unassigner_species.fasta) |

The other tables in `outputs/v1.2.0/tables/` record how each choice was made.
[`BUILDING.md`](BUILDING.md#what-it-produces) lists them.

## Which region tells the species apart?

| Region | Species compared | With a sequence of their own | With the sequence of another species |
|---|---|---|---|
| V1-V2 | 363 | 329 | 34 |
| V1-V3 | 362 | 331 | 31 |
| V3 | 444 | 177 | 267 |
| V3-V4 | 444 | 273 | 171 |
| V3-V5 | 443 | 284 | 159 |
| V4 | 444 | 174 | 270 |
| V4-V5 | 443 | 201 | 242 |
| V5-V6 | 442 | 171 | 271 |
| V6 | 382 | 94 | 288 |

The table compares the type strains. `species_by_region.csv` names the closest species of each one, and at how many
positions the two differ. Strains of one species differ too, so species a few positions apart can still be confused.
A species is left out where its sequence begins or ends inside the region, as nearly all of those left out at V1-V2 and V1-V3
do, or differs from a primer at more than one position. At V6 that is the primer 1046R, so a study with this primer may
miss them too.

## Reading the tables

- **Names are LPSN's.** No name is changed on the basis of ANI. `genomes.csv` gives the name NCBI files a
  genome under, its current LPSN name, and the species of the closest type genome, in separate columns.
- **ANI, coverage and 16S identity are given as values, without a verdict.** In `genomes.csv` the values are
  NCBI's, and so are the terms in `ncbi_match_status`, `ncbi_taxonomy_check` and `ncbi_type_category`
  ([NCBI's description](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/README_ANI_report_prokaryotes.txt)).
  Between type strains they are from fastANI 1.34 at its default settings.
- **Read ANI together with coverage.** A high ANI over a small part of a genome says nothing about the
  species. Species are commonly separated at 95 to 96% ANI. Published coverage criteria differ: NCBI has
  used 90% ([Ciufo et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6978984/)) and GTDB uses 50%
  ([release 207](https://forum.gtdb.ecogenomic.org/t/announcing-gtdb-r07-rs207/264)). Some valid species
  lie above 95% to each other, so ANI alone does not name a genome.
- **A genome that is itself from type material is compared with the other type genomes.** Where its species
  has only that one, `closest_species` names another species. That is no error in its name.
- **37 type strains have no type genome** in the database, among them *Lacticaseibacillus casei*.
  `missing_type_genome_reason` says why. They have no ANI to other type strains.
- **Six type strains have no 16S sequence**, and `missing_16s_reason` says why. For five of them one or more
  amplicon regions could still be recovered, listed in `regions_recovered`.

## Name the species in an amplicon data set

```bash
conda activate ltdb_classifier
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/ --seqtab counts.tsv
```

The workflow names a species where the region supports one, and otherwise lists the species it cannot rule out at
97.5% identity. It runs on Linux, with DADA2 and Unassigner, which you cite with it. [`workflow/README.md`](workflow/README.md)
gives the commands that set it up once, the input format and a short test run.

## Update the database yourself

```bash
bash src/run.sh pipeline                     # fetch the newest LPSN and NCBI data, build outputs/<date>/
bash workflow/build_references.sh <date>     # let the amplicon workflow use it
```

The first command takes about an hour and leaves this release as it is. [`BUILDING.md`](BUILDING.md) says what
it needs, and how to reproduce this release byte for byte.

## Cite and reuse

Cite the article and the version you used. [`CITATIONS.md`](CITATIONS.md) has both references. The DOI
[10.5281/zenodo.20673516](https://doi.org/10.5281/zenodo.20673516) always leads to the newest version.

Code is under MIT and the data under CC BY 4.0. LPSN's nomenclature stays under CC BY-SA 4.0, NCBI
records are in the public domain, and the files in `article_v1.1.0/workflow/patches/` are under GPL-2.0-or-later. Details are in [`LICENSE`](LICENSE), [`LICENSE-DATA`](LICENSE-DATA) and
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

## Funding

S.A.O. was a University of Adelaide International Scholarship Holder. Additional project funding was provided by
BioLaffort, Floirac, France [UA205016]. K.M.S. was funded by the Australian Government through The Department of
Agriculture, Fisheries and Forestry (DAFF) as part of the Soil Science Challenge [4-H4T2O3R]. V.J. and J.M.G. were
funded by Wine Australia in partnership with Adelaide University [UA 1803_2.1].

## Declaration of Generative AI and AI-assisted technologies in the writing process

During the preparation of this work, the authors used Claude Code (Anthropic, Claude Opus 4.7-5.5, and Fable 5.2) to
assist in writing the R, Python and shell code of the LactoTypeDB build pipeline, the amplicon workflow and the
analysis and figure scripts.
