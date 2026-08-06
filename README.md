# LactoTypeDB

A type-anchored whole-genome and 16S rRNA gene reference for the family *Lactobacillaceae*, built
from LPSN (nomenclature) and NCBI (assemblies, CheckM, 16S). It holds every validly published name
in the family, each carrying a representative type genome and a full-length 16S rRNA gene sequence
where one exists. In v1.0.0 that is 467 type strains across 441 species: 433 representative
genomes, and 460 sequences covering 434 species. Seven type strains abstain, each deposited as a
row carrying the reason no type-anchored sequence was found. For five of them a complete amplicon
region is still recoverable, and `regions/` deposits it as a novelty-hunting fallback.

The build is deterministic. Every table and the FASTA are byte-reproducible from a frozen
snapshot of the source data. `outputs/v1.0.0/` is the deposited release.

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

The build checks each external tool's version at run time (barrnap 1.10.5, ribotyper /
Ribovore 1.0.5, vsearch 2.31.0, fastANI 1.34) and refuses to run under any other, so the
artefact cannot silently drift on a version substitution. `src/version.py` is the single
definition of every pin, with the date it was set and the upstream it tracks. The versions listed
here are a copy of it, and `src/run.sh test` asserts the copies agree.

## 2. Reproduce the deposited database

    bash src/run.sh pipeline frozen              # the snapshot CURRENT.json names
    bash src/run.sh pipeline frozen 2026-07-11   # a specific locked snapshot, named explicitly

Rebuilds every table and the FASTA from the frozen source snapshot in `data/inputs/frozen/` into
`outputs/v1.0.0/`. `2026-07-11` is the snapshot published with the article, and both forms
above reproduce it. No NCBI or LPSN credentials are needed. The staging step re-fetches any
type-genome assembly not already under `data/genomes/` from NCBI (by accession, md5-verified).
With the deposited genome archive in place it runs fully offline and reproduces byte-exactly. A
fresh NCBI fetch is byte-stable for most assemblies but not for the few GenBank ones revised in
place, which is why the genomes are archived on Zenodo (see [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md)).

Reproduction is verified by comparing `outputs/v1.0.0/RUN.json` (every output's sha256) against
the deposited one.

## 3. Or build fresh from the live sources

Set credentials once (they stay outside the repo, in a 0600 file):

    cp .env.example ~/.lactotypedb.env
    chmod 600 ~/.lactotypedb.env
    # edit ~/.lactotypedb.env and fill in your keys

Then:

    bash src/run.sh pipeline          # live pull (LPSN + NCBI), then build

The pull walks *Lactobacillaceae* from LPSN record 728 (by parent id, never a name search),
matches NCBI on the taxid subtree (by taxid column, never the organism name), fetches CheckM
values and type-strain 16S, freezes a dated snapshot with sha256 provenance, then builds from
it. It never reads the network again after the snapshot is frozen.

Each live run writes a fresh dated snapshot under `data/inputs/frozen/` and builds it into
`outputs/<snapshot-date>/`, never overwriting a deposited release, with
`changelog_<snapshot-date>.csv` listing what changed from the most recent release. This is how you
refresh the database to newer LPSN and NCBI data. Cutting a new numbered release is a separate,
deliberate step: add the version and its snapshot date to `RELEASES` in `src/version.py` and set
`VERSION` to it, after which that snapshot builds into `outputs/<version>/` instead.

## What it produces

`outputs/v1.0.0/`:

- `lactotypedb.fasta`: 460 full-length 16S rRNA gene sequences, one per type strain that carries
  one, covering 434 of the 441 species (the reference)
- `tables/`: 19 tables. `codes` (taxonomy) and `synonyms`; `assemblies`, every assembly in the
  taxid subtree with its from-type class; `type_genomes` and `type_genome_ranking`, the candidate
  genomes per code and the rank order that selects one; `representative_genome`, the genome
  selected; `staging`, the assembly and annotation files the build read, with a sha256 each;
  `operons`, every 16S rRNA gene copy extracted; `representatives`, the deposited sequence per
  code; `qc_contaminated_genomes` (quarantine); `ani_type_genome_pairs` and
  `ani_coherence_type_genomes`, the within-species ANI; `operon_concordance` (deposited 16S vs the
  type strain's LPSN 16S accession); the two `fallback_*` tables; the two ledgers; and the two
  universe-count tables
- `lactotypedb_v1.0.0.xlsx`: the whole database as one browsable workbook, a convenience
  rendering of the tables above, readable without running anything. It is written
  deterministically (fixed document timestamps, ZIP members in sorted order) and so is
  byte-identical on every run of the locked environment. It renders the tables and adds nothing to
  them, so it is the one shipped output not hashed into `RUN.json`. The tables are the
  reproducibility contract.
  Requires `openpyxl` (in the environment). If that is absent the tables still build.
- `regions/`: per-region 16S for novelty hunting, from `src/fallback.py`.
  `reference/<REGION>.fasta` is the reference cut to each amplicon region. `fallback/<REGION>.fasta`
  is the same regions recovered for the type strains that abstain, so a read from one of those
  species is not called novel merely because the reference has no full-length sequence for it.
  [`regions/README.md`](outputs/v1.0.0/regions/README.md) states the extraction rule and how to use
  the files. See [The novelty-hunting fallback](#the-novelty-hunting-fallback).
- `deliverables_summary.csv`: the headline counts of this build, one row per metric, with the
  breakdown each is composed of
- `changelog_v1.0.0.csv`: one row per code, against the previous release. v1.0.0 is the earliest
  release and has no baseline, so all 467 rows are first entries, 460 `added` and 7 `abstained`
- `RUN.json`: the locked snapshot date and every output's sha256

## The novelty-hunting fallback

Seven type strains carry no full-length 16S, so a read from one of those species matches nothing in
the reference and is reported as novel. The reference is incomplete for those seven species, and the
report describes the query instead. A full-length sequence for them does not exist, but a **complete
amplicon region often does**. A 500 nt genome fragment can carry an intact V3-V4 while falling below
the length floor a full-length reference entry has to clear.

`bash src/run.sh fallback` builds, for each of the nine amplicon regions in `src/primers.tsv`:

- `regions/fallback/<REGION>.fasta`, the region recovered for the abstaining type strains, from
  their LPSN 16S rejected at the full-length gate and from sub-full-length barrnap 16S loci in
  their type genomes. On the v1.0.0 snapshot this fills 32 of the 63 species-by-region cells,
  covering 5 of the 7 abstaining species.
- `regions/reference/<REGION>.fasta`, the deposited reference cut by the same rule. This is the
  comparison set and the source of each region's admission window.
- `tables/fallback_pool.csv` and `tables/fallback_regions.csv`, one row per candidate and per
  candidate-region, each carrying the reason it was admitted or not, so every candidate is
  accounted for in the tables.

It is a **second-pass screen, never part of the reference**: screen a read against the reference
first, and only if it comes back novel screen it against the matching region file. Its members
failed the reference's own admission gates, and a `fallback_never_in_reference` check enforces the
separation. `Lactobacillus rogosae` is excluded by measurement rather than by name. Its LPSN 16S is
80.3% to the family, a sound 16S of the wrong organism, and admitting it would manufacture false
non-novelty.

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
them with `bash validation/run_all.sh`;
[`validation/README.md`](validation/README.md) states what each one asserts and catches.

## Repository layout

    src/                     the build pipeline, entered only through `src/run.sh`
    src/primers.tsv          the amplicon regions and their primers, with citations (one definition)
    validation/              standalone build-only guards, each shown able to go to FAIL
    data/inputs/frozen/      the dated LPSN and NCBI source snapshot the build reads
    data/qc/                 the known out-of-family sequence the coherence guard must reject
    outputs/v1.0.0/          the deposited release: FASTA, tables, RUN.json, workbook
    outputs/classifier/      the same 460 records in the amplicon workflow's own header
                             convention, plus the two sets its steps and tests read
    workflow/                the amplicon workflow, entered through
                             `workflow/classify_amplicons.sh`, with its two worked examples
    environment.yml          the pinned conda toolchain for the database build, with its
                             dependency closure pinned byte-exactly in the .lock. The amplicon
                             workflow uses its own, workflow/env/environment.yml, which pins a
                             different set.

## The amplicon workflow

`workflow/` assigns each amplicon sequence variant the deepest taxonomic rank its own evidence
supports, and abstains above that rank. Everything it reads is in this repository.

```bash
bash workflow/env/build_env.sh
bash workflow/classify_amplicons.sh --input queries.fasta --region V3-V4 --outdir results/
```

Four steps. A family and genus call by DADA2 against SILVA, a species rule-out by Unassigner against
this database, an artefact cascade by VSEARCH, and one reporting rule. Steps 3 and 4 run no
classifier, so the only species-level reference in the workflow is the one step 2 is given.

The workflow orchestrates published tools and redistributes none of them.
[`workflow/README.md`](workflow/README.md) gives the four steps, what each reference is and how to
regenerate it, and which tools to cite.

Its result is tables. Figures are built from those tables elsewhere.

## Data availability

Everything needed to reproduce the database is **in this repository**. There is no download
step before `bash src/run.sh pipeline frozen` works.

- `data/inputs/frozen/` (26 MB) is the dated LPSN, NCBI, 16S, and PGAP snapshot the build reads.
  It ships here because these are the inputs that cannot be re-fetched: the services move, and
  PGAP annotations are revised or withdrawn upstream.
- `outputs/v1.0.0/` (8.5 MB) is the deposited release, with `RUN.json` recording a sha256 for
  every output and every frozen source.
- Genome assemblies are **not** in this repository. The build re-fetches them from NCBI by
  accession (md5-verified). Because a fresh GenBank fetch is not guaranteed byte-identical, the
  genome archive is deposited on Zenodo for exact, offline reproduction (see
  [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md)).

The 16S classifier is a separate project with its own working tree, kept out of this repository.
Four reference sets from its output directory do ship, under `outputs/classifier/`, thirty files in
all, because the amplicon workflow and its tests cannot run without them. `ZENODO_MANIFEST.md` names
those four and says why each is needed. The classifier evidence tables cited by the accompanying article are deposited
separately. See [`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md) for exactly what is deposited where, and
what is deliberately deposited nowhere.

## Licence

- **Code**: MIT ([`LICENSE`](LICENSE)), except `workflow/patches/*.patch`. Those are modifications
  of two GPL-2.0-or-later tools and travel under those tools' terms, not under MIT.
- **Data**: CC BY 4.0, except LPSN-derived nomenclature (CC BY-SA 4.0, attribution to the DSMZ,
  as LPSN requires) and NCBI records (public domain). See [`LICENSE-DATA`](LICENSE-DATA).
- Redistribution notice and the licence status of every external tool this build calls:
  [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- Academic citations for those tools: [`CITATIONS.md`](CITATIONS.md).
