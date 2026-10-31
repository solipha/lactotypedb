# LactoTypeDB

> **Release v1.0.0 is deprecated.** Use v1.1.0, which corrects errors in v1.0.0 and adds a
> per-sample chimera screen and new output columns to the amplicon workflow.
> [`CHANGELOG.md`](CHANGELOG.md) lists every change.

A type-strain whole-genome and 16S rRNA gene reference for the family *Lactobacillaceae*, built
from LPSN (nomenclature) and NCBI (assemblies, CheckM, 16S). It holds every validly published name
in the family, each carrying a representative type genome and a full-length 16S rRNA gene sequence
where one exists. In v1.1.0 that is 467 type strains across 441 species: 433 representative
genomes covering 413 species, and 460 sequences covering 434 species. Seven type strains abstain,
each deposited as a row carrying the reason no eligible sequence was found. For five of them a
complete amplicon region is still recoverable, and `regions/` deposits it as a per-region fallback
set.

The build is deterministic. Every table and the FASTA are byte-reproducible from a frozen
snapshot of the source data and the deposited genome archive. `outputs/v1.1.0/` is the deposited
database release.

This is repository release v1.1.0, which carries database release v1.1.0. It supersedes release
v1.0.0, which is deprecated. Both are built from the same snapshot, the 460 sequences of v1.1.0 are
byte-identical to those of v1.0.0, and [`CHANGELOG.md`](CHANGELOG.md) lists what each release
changes. The worked example in [`workflow/case_food/`](workflow/case_food/README.md) reproduces the
counts the accompanying article reports for that study, and its README gives the sha256 of the
outcome table a run reproduces byte for byte. Use the latest release, listed at
https://github.com/solipha/lactotypedb/releases/latest and archived on Zenodo under the
all-versions DOI [10.5281/zenodo.20673516](https://doi.org/10.5281/zenodo.20673516).

**Jump to:** [Reproduce the deposited database](#2-reproduce-the-deposited-database) | [Build fresh from the live sources](#3-or-build-fresh-from-the-live-sources) | [What it produces](#what-it-produces) | [The amplicon workflow](#the-amplicon-workflow) | [Data availability](#data-availability)

## Requirements

- conda (or mamba)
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
    pip install "lpsn>=1.0.0"     # the lock covers conda packages only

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

The build rewrites `outputs/v1.1.0/` in place. Copy the deposited release first, into a folder that
does not yet exist, to check the rebuild against. In a git clone, `git status --short
outputs/v1.1.0` must print nothing before the copy is taken. Otherwise take the copy from git with
the command given below.

    cp -a outputs/v1.1.0 ../lactotypedb_v1.1.0_deposited
    bash src/run.sh pipeline frozen 2026-07-11

The build rebuilds every table and the FASTA from the frozen source snapshot in
`data/inputs/frozen/` into `outputs/v1.1.0/`. `2026-07-11` is the snapshot published with the
article. Without a date, `bash src/run.sh pipeline frozen` builds the snapshot that
`data/inputs/frozen/CURRENT.json` names. That is 2026-07-11 in a fresh clone, and a live build
(section 3) replaces it with its own. No NCBI or LPSN credentials are needed. Then compare the
rebuild with the copy, file by file, and by each record's 16S sequence and each code's
representative genome:

    diff -rq ../lactotypedb_v1.1.0_deposited outputs/v1.1.0    # lists the files that differ
    python3 validation/guard_reproduce.py ../lactotypedb_v1.1.0_deposited

In a git clone, the copy can also be taken from git, before or after the build, with
`git archive --prefix=lactotypedb_v1.1.0_deposited/ HEAD:outputs/v1.1.0 | tar -x -C ..`.

**With the genome archive.** Download `lactotypedb-v1.1.0-genomes.tar.gz` from the Zenodo record
(see [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md)) and extract it before the build:

    tar xzf lactotypedb-v1.1.0-genomes.tar.gz -C data      # writes data/genomes/

Before extracting, move aside any `genomes/` folder an earlier build left in `data/`. Where a folder
holds both `<accession>.fna.gz` and `<accession>.fna`, the build reads the `.fna.gz`, so a genome an
earlier build downloaded would take the place of the archive's copy. The build then runs offline and
`guard_reproduce.py` passes. In the locked environment (section 1), `diff` lists no file. A fresh
solve on 2026-10-29, with openpyxl 3.1.5, also listed no file. A solve that selects another openpyxl
or zlib version can change the workbook.

**Without the genome archive.** The staging step downloads from NCBI each type genome the CheckM
admission check does not reject, stores it as `.fna.gz`, and keeps a download only after it passes
NCBI's md5 checksum and a full decompression. A rebuild made this way reproduces the FASTA and every
table apart from `tables/staging.csv`, which records the path, size and sha256 of each genome and
PGAP file the staging step stages. A genome row differs wherever the archive holds the file
uncompressed, or the file NCBI serves differs from the archived one, for example in its sequence
headers. `diff` then also lists `RUN.json`, which records the sha256 of `staging.csv`.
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
taxid subtree by the taxid column, fetches CheckM values and type-strain 16S, freezes a dated
snapshot with sha256 provenance, then builds from it. Once the snapshot is frozen, the build reads
only the snapshot and the genome assemblies it stages, and downloads from NCBI any that
`data/genomes/` lacks.

Each live run writes a fresh dated snapshot under `data/inputs/frozen/` and builds it into
`outputs/<snapshot-date>/`, never overwriting a deposited release, with
`changelog_<snapshot-date>.csv` listing what changed from the most recent release. This is how you
refresh the database to newer LPSN and NCBI data. Cutting a new numbered database release is a
separate, deliberate step. Add the version and its snapshot date to `RELEASES` in `src/version.py`
and set `VERSION` to it, after which that snapshot builds into `outputs/<version>/` instead.

## What it produces

`outputs/v1.1.0/`:

- `lactotypedb.fasta`: 460 full-length 16S rRNA gene sequences, one per type strain that carries
  one, covering 434 of the 441 species (the reference)
- `tables/`: 19 tables. `codes` (taxonomy) and `synonyms`; `assemblies`, every assembly in the taxid
  subtree with its from-type class; `type_genomes` and `type_genome_ranking`, the candidate genomes
  per code and the rank order that selects one; `representative_genome`, the genome selected;
  `staging`, the assembly and annotation files the build read, with a sha256 each; `operons`, every
  16S rRNA gene copy extracted; `representatives`, the deposited sequence per code;
  `qc_contaminated_genomes` (quarantine); `ani_type_genome_pairs` and `ani_coherence_type_genomes`,
  the ANI between the admitted, non-quarantined type genomes of each type strain, a check the build
  reports and does not act on; `operon_concordance` (deposited 16S vs the type strain's LPSN 16S
  accession); the two `fallback_*` tables; the two ledgers; and the two universe-count tables
- `lactotypedb_v1.1.0.xlsx`: the whole database as one browsable workbook, a convenience
  rendering of the tables above, readable without running anything. It is written
  deterministically (fixed document timestamps, ZIP members in sorted order) and so is
  byte-identical on every run of the locked environment. It renders the tables and adds nothing to
  them, so it is the one shipped output not hashed into `RUN.json`. The tables are the
  reproducibility contract.
  Requires `openpyxl` (in the environment). If that is absent the tables still build.
- `regions/`: the per-region fallback set and the reference cut to the same regions, from
  `src/fallback.py`. `reference/<REGION>.fasta` is the reference cut to each amplicon region.
  `fallback/<REGION>.fasta` holds the same regions recovered for the abstaining type strains, so the
  amplicon workflow can name a variant of one of those species although the reference holds no
  full-length sequence for it. [`regions/README.md`](outputs/v1.1.0/regions/README.md) states the
  extraction rule. See [The per-region fallback set](#the-per-region-fallback-set).
- `deliverables_summary.csv`: the headline counts of this build, one row per metric, with the
  breakdown each is composed of
- `changelog_v1.1.0.csv`: one row per code, against the latest release built from an earlier
  snapshot. `RELEASES` in `src/version.py` lists no such release, so all 467 rows are first
  entries, 460 `added` and 7 `abstained`.
- `RUN.json`: the locked snapshot date, the sha256 of the six source files
  `data/inputs/frozen/CURRENT.json` names, and the sha256 of every output apart from the workbook
  and `RUN.json` itself

## The per-region fallback set

Seven type strains carry no eligible full-length 16S rRNA gene sequence, so a variant from one of
those species matches nothing in the reference and would be reported as a candidate undescribed
unit, because the reference is incomplete for those seven species. A **complete amplicon region
often exists** for them. A 500 nt genome fragment can carry an intact V3-V4 insert while falling
short of the criteria a genome copy has to meet to enter the reference: a complete copy, every base
unambiguous, at least 1,400 nt, passing ribotyper, from a type genome the build admits and does not
quarantine. A deposited type-strain 16S record has to reach 1,400 nt with at most 1% ambiguous
bases, and reach the 86.5% family boundary.

`bash src/run.sh fallback` builds, for each of the nine amplicon regions in `src/primers.tsv`:

- `regions/fallback/<REGION>.fasta`, the region recovered for the abstaining type strains, from
  their LPSN 16S records that failed the full-length criteria and from sub-full-length barrnap 16S
  loci in their type genomes. On the 2026-07-11 snapshot this fills 32 of the 63 species-by-region
  cells, covering 5 of the 7 abstaining species.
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
[`regions/README.md`](outputs/v1.1.0/regions/README.md) states. *Lactobacillus rogosae* is excluded
by measurement. Its LPSN 16S is 80.3% to the family, below the 86.5% family boundary, so it is the
16S of an organism outside the family, and admitting it would name variants of that organism *L.
rogosae*.

A region is the primer-flanked insert with primers removed, located by exact or one-mismatch match
over the deambiguated primer. There is no partial-primer match and no alignment fallback, so an
extracted region is one whose primer sites were both found whole, and no external tool is needed.
The rule's semantics are matched to `trimragged` (Unassigner 1.1.1, Tanes 2024), which is what cuts
regions in the companion classifier. `src/test_fallback.py` proves the match insert-by-insert
against real `trimragged` output and fails on any difference.

## Individual stages

    bash src/run.sh {acquire|build|stage|operons|emit|fallback|ani_coherence|accounting|summary|supplement|finalize}
    bash src/run.sh test           # the primitives, each shown going to FAIL
    bash src/run.sh checks         # every invariant, against the input it fires on
    bash src/run.sh checks --fail  # the same invariants, each printed as it fires

`fallback` writes `regions/` and the two `fallback_*` tables, and runs after `emit`, whose
abstention ledger it reads. `ani_coherence` writes the two `ani_*` tables and runs after
`fallback`. `supplement` writes `tables/operon_concordance.csv` and the `.xlsx` workbook. It runs
after `summary` and before `finalize` in the full pipeline.

`validation/` holds guards the pipeline never imports, so none can change a build output. Each
passes on the real data, then injects the defect it guards against and shows itself failing. Run
them with `bash validation/run_all.sh`.
[`validation/README.md`](validation/README.md) states what each one asserts and catches.

## Repository layout

    src/                     the build pipeline, entered only through src/run.sh
    src/primers.tsv          the amplicon regions and their primers, with citations (one definition)
    validation/              standalone build-only guards, each shown able to go to FAIL
    data/inputs/frozen/      the dated LPSN and NCBI source snapshot the build reads
    data/qc/                 the known out-of-family sequence the coherence guard must reject
    outputs/v1.1.0/          the deposited database release: FASTA, tables, RUN.json, workbook
    outputs/classifier/      the same 460 records in the amplicon workflow's own header
                             convention, plus the two sets its steps and tests read and the
                             files of one sensitivity analysis
    workflow/                the amplicon workflow, entered through
                             workflow/classify_amplicons.sh, with its two worked examples
    environment.yml          the pinned conda toolchain for the database build, with its
                             dependency closure pinned byte-exactly in the .lock. The amplicon
                             workflow uses its own, workflow/env/environment.yml, which pins a
                             different set.

## The amplicon workflow

`workflow/` assigns each amplicon sequence variant the deepest taxonomic rank its own evidence
supports, and abstains above that rank. Everything it reads is in this repository apart from the
SILVA v138.2 training set, which the user supplies and step 1 checks by its md5 checksum.

```bash
bash workflow/env/build_env.sh
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/ \
    --seqtab counts.tsv
```

`--seqtab` takes the study's per-sample read counts, a table with the columns `sample`, `sequence`
and `count` covering every variant the study holds, inside the family and outside it. Step 3's
chimera screen reads it. Without it the screen is skipped, and every output row records the skip.

Four steps: a family and genus call by DADA2 against SILVA, a species rule-out by Unassigner against
this database, an artefact cascade by vsearch, and the reporting rule. Step 3 applies a chimera
screen and ordered filters, and step 4 applies the reporting rule. Species names come from the
reference given to step 2 and, for five of the seven abstaining type strains, from the region
inserts that step 3 searches: the per-region fallback set and the inserts cut from their rrn copies.

The workflow orchestrates published tools and redistributes none of them.
[`workflow/README.md`](workflow/README.md) gives the four steps, what each reference is and how to
regenerate it, and which tools to cite.

Its result is tables. Figures are built from those tables elsewhere.

## Data availability

Everything the build reads is **in this repository**, apart from the genome assemblies.
`bash src/run.sh pipeline frozen` downloads the assemblies it stages from NCBI itself, so it needs
no separate download step. The genome archive on Zenodo supplies them for the offline rebuild
that section 2 describes.

- `data/inputs/frozen/` (26 MB) is the dated LPSN, NCBI, 16S, and PGAP snapshot the build reads.
  It ships here because these are the inputs that cannot be re-fetched: the services move, and
  PGAP annotations are revised or withdrawn upstream.
- `outputs/v1.1.0/` (8.5 MB) is the deposited database release, with `RUN.json` recording a sha256
  for 42 of its outputs, all but the workbook `lactotypedb_v1.1.0.xlsx` and `RUN.json` itself, and
  for the six source files `data/inputs/frozen/CURRENT.json` names. Each source's `manifest.json`
  under `data/inputs/frozen/` records one for every file of that source.
- Genome assemblies are **not** in this repository. The build downloads from NCBI, by accession,
  each assembly it stages that is not already in `data/genomes/`, and checks it against NCBI's md5
  checksum. The genome archive deposited on Zenodo holds every assembly the build stages (see
  section 2 and [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md)).

The 16S classifier is a separate project with its own working tree, kept out of this repository.
Four reference sets from its output directory ship under `outputs/classifier/`, because the amplicon
workflow and its tests cannot run without them. The five files of the sensitivity analysis of the
107 type genomes whose 16S search never ran ship there too, thirty-seven files in all.
`ZENODO_MANIFEST.md` names them and says why each ships. The classifier evidence tables cited by the
accompanying article are deposited separately. See [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md) for
exactly what is deposited where, and what is deliberately deposited nowhere.

## Licence

- **Code**: MIT ([`LICENSE`](LICENSE)), except `workflow/patches/*.patch`. Those are modifications
  of two GPL-2.0-or-later tools and travel under those tools' terms, not under MIT.
- **Data**: CC BY 4.0, except LPSN-derived nomenclature (CC BY-SA 4.0, attribution to the DSMZ,
  as LPSN requires) and NCBI records (public domain). See [`LICENSE-DATA`](LICENSE-DATA).
- Redistribution notice and the licence status of every external tool this build calls:
  [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- Academic citations for those tools: [`CITATIONS.md`](CITATIONS.md).
