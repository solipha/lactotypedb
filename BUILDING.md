# Building LactoTypeDB

How to rebuild this release, how to build a newer one, and what the build does. To use the database you
need none of this: the files are in [`outputs/v1.2.0/`](outputs/v1.2.0/).

This page describes the current release, v1.2.0, built from LPSN, NCBI and INSDC data of 16 December 2026.
The version in the published article, v1.1.0, is rebuilt from its own tag
([`article_v1.1.0/README.md`](article_v1.1.0/README.md)).

The build is deterministic. Every table and the FASTA come out byte for byte the same from the frozen
source data and the genome archive.

**Jump to:** [Build the environment](#1-build-the-environment) | [Reproduce the deposited database](#2-reproduce-the-deposited-database) | [Build fresh from the live sources](#3-or-build-fresh-from-the-live-sources) | [What it produces](#what-it-produces) | [How a 16S sequence is chosen](#how-a-16s-sequence-is-chosen) | [Repository layout](#repository-layout) | [Where the data are](#where-the-data-are)

## Requirements

- Linux on x86-64, with `curl`, `unzip`, `perl`, `flock` and `/usr/bin/time` (on Ubuntu the package
  `time`). The external tools of step 1 below are Linux builds.
- conda (or mamba). The environment files name conda-forge and bioconda and no other channel.
- Disk space: 2.2 GB for the build environment, 0.8 GB for Ribovore, 0.5 GB for the genomes, and for
  the amplicon workflow 0.5 GB and, for R with dada2, 1.6 GB.
- Time, measured on a 16-core desktop: each environment under a minute, a rebuild from the frozen
  snapshot about 9 minutes, and a live build about an hour, most of it downloads.
- An NCBI API key, free: https://www.ncbi.nlm.nih.gov/account/ (Settings -> API Key Management)
- An LPSN account, free: https://lpsn.dsmz.de/ (only for a live rebuild, not for reproduction)

## 1. Build the environment

Two steps: the conda toolchain, then ribotyper (which is not a conda package).

    conda env create -f environment.yml
    conda activate lactotypedb

That installs the pinned toolchain: barrnap, vsearch, fastANI, infernal, NCBI datasets,
biopython, pandas, openpyxl, pytest, and the `lpsn` client.

For a byte-exact environment rather than a fresh solve, build from the lock instead. It records
which conda packages were installed, not just which were asked for:

    conda create -n lactotypedb --file lactotypedb.linux-64.lock
    conda activate lactotypedb

Then install **Ribovore 1.0.5**, which provides `ribotyper` and bundles its own infernal and
blast. It is not on conda or PyPI, so a script handles it:

    ./setup_external_tools.sh
    source ./lactotypedb_tools_env.sh

The script downloads NCBI's official installer, then **verifies the installed tool self-reports
the version pinned in `src/version.py` and refuses to continue otherwise**, so a silent version
substitution cannot survive setup. It writes `lactotypedb_tools_env.sh`, which exports the
`RIBO*` variables ribotyper needs and appends its bundled BLAST to `PATH` without letting it
shadow the pinned tools. That file is machine-specific and is not tracked. Regenerate it rather
than editing it.

`setup_external_tools.sh` runs one setup at a time and keeps an install that already reports the
pinned version, so a second setup, or a setup during a build, removes nothing in use.

The build checks each external tool's version at run time (barrnap 1.10.5, ribotyper /
Ribovore 1.0.5, vsearch 2.31.0, fastANI 1.34) and refuses to run under any other, so the
artefact cannot silently drift on a version substitution. `src/version.py` is the single
definition of every pin, with the date it was set and the upstream it tracks. The versions listed
here are a copy of it, and `src/run.sh test` asserts the copies agree.

## 2. Reproduce the deposited database

The build rewrites `outputs/v1.2.0/` in place. Copy the deposited release first, into a folder that
does not yet exist, to check the rebuild against. In a git clone, `git status --short
outputs/v1.2.0` must print nothing before the copy is taken. Otherwise take the copy from git with
the command given below.

    cp -a outputs/v1.2.0 ../lactotypedb_v1.2.0_deposited
    bash src/run.sh pipeline frozen 2026-12-16

The build rebuilds every table and the FASTA from the frozen source snapshot in
`data/inputs/frozen/` into `outputs/v1.2.0/`. `2026-12-16` is the snapshot of this release. Without a
date, `bash src/run.sh pipeline frozen` builds the snapshot that
`data/inputs/frozen/CURRENT.json` names. That is 2026-12-16 in a fresh clone, and a live build
(section 3) replaces it with its own. No NCBI or LPSN credentials are needed. Then compare the
rebuild with the copy, file by file, and by each record's 16S sequence and each code's
representative genome:

    diff -rq ../lactotypedb_v1.2.0_deposited outputs/v1.2.0    # lists the files that differ
    python3 validation/guard_reproduce.py ../lactotypedb_v1.2.0_deposited

In a git clone, the copy can also be taken from git, before or after the build, with
`git archive --prefix=lactotypedb_v1.2.0_deposited/ HEAD:outputs/v1.2.0 | tar -x -C ..`.

**With the genome archive.** Download `lactotypedb-v1.2.0-genomes.tar.gz` from the Zenodo record
(see [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md)) and extract it before the build:

    tar xzf lactotypedb-v1.2.0-genomes.tar.gz -C data      # writes data/genomes/

Before extracting, move aside any `genomes/` folder an earlier build left in `data/`. The build then runs offline and
`guard_reproduce.py` passes. In the locked environment (section 1), `diff` lists no file. A fresh
solve of `environment.yml` can select another openpyxl or zlib version, which can change the workbook.

**Without the genome archive.** The staging step downloads from NCBI each type genome the CheckM
admission check does not reject, stores it as `.fna.gz`, and keeps a download only after it passes
NCBI's md5 checksum and a full decompression. A rebuild made this way reproduces the FASTA and every
table apart from `tables/staging.csv`, which records the path, size and sha256 of each genome and
PGAP file the staging step stages. A genome row differs wherever the file NCBI serves differs from the archived one, for
example in its sequence headers. `diff` then also lists `RUN.json`, which records the sha256 of `staging.csv`.
`guard_reproduce.py` passes. The staging step downloads the files NCBI serves on the day, so a later
rebuild can differ further, for example where NCBI renames a contig that a 16S copy is extracted
from.

## 3. Or build fresh from the live sources

Set credentials once (they stay outside the repo, in a 0600 file):

    cp .env.example ~/.lactotypedb.env
    chmod 600 ~/.lactotypedb.env
    # edit ~/.lactotypedb.env and fill in your keys

Then:

    bash src/run.sh pipeline          # live pull (LPSN + NCBI), then build

The pull walks *Lactobacillaceae* from LPSN record 728 by parent identifier, matches NCBI on the
taxid subtree by the taxid column, fetches CheckM values, NCBI's ANI report and type-strain 16S, freezes a dated
snapshot with sha256 provenance, then builds from it. Once the snapshot is frozen, the build reads
only the snapshot and the genome assemblies it stages, and downloads from NCBI any that
`data/genomes/` lacks.

Each live run writes a fresh dated snapshot under `data/inputs/frozen/` and builds it into
`outputs/<snapshot-date>/`, never overwriting a deposited release, with
`changelog_<snapshot-date>.csv` listing what changed from the most recent release. This is how you
refresh the database to newer LPSN and NCBI data. The date is the day the fetch began, in UTC.

Each download is compared with what the server announced. Where one is short, or the fetch is interrupted, the run
stops, and you start it again. Genomes already downloaded are kept, and a snapshot that is not whole is never built.

To use the new data in the amplicon workflow too, run in its environment:

    conda activate ltdb_classifier
    bash workflow/build_references.sh <snapshot-date>

To go back to this release, in a git clone:

    git checkout data/inputs/frozen/CURRENT.json outputs/classifier workflow/refs

Cutting a new numbered database release is a separate, deliberate step. Add the version and its
snapshot date to `RELEASES` in `src/version.py` and set `VERSION` to it, after which that snapshot
builds into `outputs/<version>/` instead.

For the changelog and the front page of a new release, `src/species_changes.py` writes the block "Species added and
removed": the species that are new, removed, renamed or united with another, by LPSN's record numbers and synonym links.

    python3 src/species_changes.py <folder of the release before> outputs/<version> \
        --old-version <its name> --new-version <version> --old-released <date> --new-released <date>

`bash src/run.sh test` stops where `CHANGELOG.md` or the front page hold other lines than it writes. It also runs on a build
from newer data, `outputs/<snapshot-date>/`, to show what LPSN changed since the release.

## What it produces

`outputs/v1.2.0/`:

- `README.md`: the date of the data, how well each region tells the species apart, and what each column
  of the main tables holds
- `type_strains.csv`: one row per type strain, the table to open first
- `genomes.csv`: one row per genome assembly of the family, with NCBI's ANI and coverage to its closest
  type genome
- `species_by_region.csv`: for each species and amplicon region, the closest other species and the number
  of positions at which they differ there
- `lactotypedb.fasta`: 465 16S rRNA gene sequences, one per type strain that has one, of 439 of the 445
  species
- `lactotypedb_v1.2.0.xlsx`: the main tables as one workbook. It adds nothing to them and is the one
  output not hashed into `RUN.json`.
- `regions/`: the reference cut to each amplicon region, and [the per-region fallback
  set](#the-per-region-fallback-set)
- `changelog_v1.2.0.csv`: one row per type strain, its 16S sequence against that of v1.1.0. `edit_distance` counts every
  position, also where one of the two is longer at an end
- `RUN.json`: the snapshot date, and the sha256 of each source file and of each output apart from the
  workbook and itself
- `tables/`, how each choice was made:

| Table | What it holds |
|---|---|
| `codes`, `synonyms` | the names of LPSN, and which name each synonym leads to |
| `assemblies`, `genome_ledger` | every assembly of the family at NCBI, and the label it was given with the reason |
| `type_genomes`, `type_genome_ranking`, `representative_genome` | the genomes of type strains, their order, and the one selected |
| `ani_between_type_strains` | fastANI between the representative type genomes, both directions, with coverage |
| `ani_type_genome_pairs` | fastANI between the genomes of one type strain. A low value means that two of them are not of one strain |
| `qc_contaminated_genomes` | the genomes set aside for a foreign 16S copy |
| `operons`, `representatives` | every 16S copy extracted, and the one deposited per type strain |
| `fallback_pool`, `fallback_regions` | the candidates of the per-region fallback set |
| `database_ledger` | every type strain, with the source of its sequence or the reason why it has none |
| `staging` | each genome and annotation file the build read, with its sha256 |

## How a 16S sequence is chosen

The genomes of a type strain are tried in this order (`type_genome_ranking`): last comes a genome whose closest other type
genome, by NCBI's ANI, belongs to another type strain. In this release that is GCF_006740305.1, filed under *Lactobacillus
delbrueckii* subsp. *delbrueckii*. Among the others, a genome with CheckM values comes before one without, RefSeq before
GenBank, the more complete assembly level, and the longer contigs.

A genome that NCBI flags as type material of one name and that agrees with a genome of another type strain at 99.9% ANI or more,
over at least 90% of both, is a genome of that other strain and is not used. Where each of the two names has one genome alone,
both stay, because nothing says which is misfiled. In this release that is GCF_001434555.1, filed under
*Amylolactobacillus amylotrophicus* (`tables/genome_ledger.csv` gives the reason).

In the first of them that has one, the first complete 16S copy represents the type strain. A copy counts as complete with
at least 1,400 nt and 99% of the length of the genome's longest copy, without an ambiguous base, and passed by ribotyper. Copies
come from NCBI's annotation, apart from those it marks as cut off. Where it leaves none, barrnap's calls serve, which can begin or end
at the end of a contig.
Where no genome has one, the 16S record LPSN names takes its place, then a RefSeq record, then another public record of the
type strain. Every step tests the sequence against the family, and a genome with a 16S copy below 86.5%
identity to it is set aside as a whole. A locus with more than 1% ambiguous bases is no such sign, because an
assembly gap lies in it.

A copy that lacks 20 or more consecutive nt of the type strain's LPSN record is passed over, because the
assembly has lost a stretch of the gene. In this release that is the copy of GCF_005405505.1, *Weissella bombi*,
which lacks 74 nt. The test needs a full record. Of the 388 sequences from genomes, 350 have one, and
every other chosen copy lacks at most 3 nt of it.

## The per-region fallback set

Six type strains carry no eligible full-length 16S rRNA gene sequence, so a variant from one of
those species matches nothing in the reference and would be reported as a candidate undescribed
unit, because the reference is incomplete for those six species. A **complete amplicon region
often exists** for them. A 500 nt genome fragment can carry an intact V3-V4 insert while falling
short of the criteria a genome copy has to meet to enter the reference: a complete copy, every base
unambiguous, at least 1,400 nt, passing ribotyper, from a type genome the build admits and does not
quarantine. A deposited type-strain 16S record has to reach 1,400 nt with at most 1% ambiguous
bases, and reach the 86.5% family boundary.

`bash src/run.sh fallback` builds, for each of the nine amplicon regions in `src/primers.tsv`:

- `regions/fallback/<REGION>.fasta`, the region recovered for the abstaining type strains, from
  their LPSN 16S records that failed the full-length criteria, from INSDC 16S records below 1,400 nt
  that NCBI flags as type material of the name, and from sub-full-length barrnap 16S loci in their
  type genomes. In v1.2.0 this fills 38 of the 54 species-by-region
  cells, covering 5 of the 6 abstaining species.
- `regions/reference/<REGION>.fasta`, the deposited reference cut by the same rule. This is the
  comparison set and the source of each region's admission window.
- `tables/fallback_pool.csv` and `tables/fallback_regions.csv`, one row per candidate and per
  candidate-region, each carrying the reason it was admitted or not, so every candidate is
  accounted for in the tables.

The set **stays separate from the reference**. Its members failed the reference's own admission
thresholds, named gates in the tables' reason strings, and a `fallback_never_in_reference` check
enforces the separation on every build. The amplicon workflow searches every in-family variant
against the matching region file before its other artefact filters, at 97.5% identity (0.975, the
`min_id` of its species rule-out step). A matching variant with an empty compatible set is reported
as that species, and a matching variant with a non-empty set gains that species (step 3 in
[`workflow/README.md`](workflow/README.md)), as
[`regions/README.md`](outputs/v1.2.0/regions/README.md) states. *Lactobacillus rogosae* is excluded
by measurement. Its LPSN 16S is 80.3% to the family, below the 86.5% family boundary, so it is the
16S of an organism outside the family, and admitting it would name variants of that organism *L.
rogosae*.

A region is the primer-flanked insert with primers removed, located by exact or one-mismatch match
over the deambiguated primer. There is no partial-primer match and no alignment fallback, so an
extracted region is one whose primer sites were both found whole, and no external tool is needed.
The rule's semantics are matched to `trimragged` (Unassigner, Tanes 2024), which is what cuts
regions in the amplicon workflow. `src/test_fallback.py` proves the match insert-by-insert
against real `trimragged` output and fails on any difference.

## Individual stages

    bash src/run.sh {acquire|build|stage|operons|emit|fallback|ani|genomes|workbook|finalize}
    bash src/run.sh test           # the primitives, each shown going to FAIL
    bash src/run.sh checks         # every invariant, against the input it fires on
    bash src/run.sh checks --fail  # the same invariants, each printed as it fires

They run in this order, and each reads what the ones before it wrote. `genomes` writes the three main tables and
the README.

`validation/` holds guards the pipeline never imports, so none can change a build output. Each
passes on the real data, then injects the defect it guards against and shows itself failing. Run
them with `bash validation/run_all.sh`.
[`validation/README.md`](validation/README.md) states what each one asserts and catches.

## Repository layout

    README.md                the front page
    outputs/v1.2.0/          the current database
    outputs/classifier/      the same sequences in the forms DADA2 and Unassigner read, and the other files
                             the amplicon workflow reads
    workflow/                the amplicon workflow, entered through workflow/classify_amplicons.sh
    src/                     the database build, entered through src/run.sh
    data/inputs/frozen/      the dated LPSN, NCBI and INSDC data the build reads
    data/qc/                 a 16S sequence from outside the family, which the family check must reject
    validation/              checks that stand apart from the build, each shown able to fail
    article_v1.1.0/          the version in the published article: its database, source data and scripts
    environment.yml          the conda environment of the build, with its exact packages in the .lock

## Where the data are

Everything the build reads is in this repository apart from the genome assemblies. The build downloads
each assembly it needs from NCBI by accession and checks it against NCBI's md5 checksum, and the genome
archive on Zenodo holds them all for a rebuild without the network. The LPSN, NCBI and PGAP data in
`data/inputs/frozen/` ship here because those services change and cannot be fetched again as they were. In the snapshot of
16 December, the 16S records of LPSN and INSDC were fetched again on 17 December, after a correction in how the build finds
them. This added the records of 12 type subspecies and changed no other record. LPSN's names were the same on both days.
[`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md) says what is deposited where.
