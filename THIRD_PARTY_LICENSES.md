# Third-party licences and redistribution notice

How LactoTypeDB relates to the third-party software and data it depends on, and why that
relationship is licence-compliant. Academic citations for the same tools are in
[`CITATIONS.md`](CITATIONS.md).

This document describes v1.2.0. The tools in section 2 are those that the database build and the amplicon
workflow call.

## 1. This repository

- **Code** is licensed **MIT** (see [`LICENSE`](LICENSE)).
- **Data** shipped in `outputs/v1.2.0/`, `outputs/classifier/` and `data/inputs/frozen/` is
  licensed **CC BY 4.0** (see [`LICENSE-DATA`](LICENSE-DATA)), **except**:
  - **LPSN-derived nomenclature** is redistributed under **CC BY-SA 4.0** with attribution to
    the DSMZ, as LPSN requires. This covers the frozen LPSN snapshot
    (`data/inputs/frozen/*/lpsn/lpsn_raw.json`), LPSN's selection of type-strain 16S
    accessions (`data/inputs/frozen/*/lpsn_16s/lpsn_16s.fasta`), the nomenclature columns
    carried into `outputs/v1.2.0/type_strains.csv`, `genomes.csv`, `tables/codes.csv` and
    `tables/synonyms.csv`, and the species names of `outputs/classifier/canonical_species.tsv`.
  - **NCBI records** (assembly metadata, and genome- and Nucleotide-derived 16S) are works of
    the U.S. Government and are in the **public domain**. This covers
    `outputs/v1.2.0/lactotypedb.fasta`, `tables/assemblies.csv`, `tables/type_genomes.csv`, the 16S
    sequence bytes in `lpsn_16s.fasta` (LPSN selected the accessions, NCBI owns the sequences),
    the 16S sequences of `outputs/classifier/db/*.fasta`, `outputs/v1.2.0/regions/`,
    `outputs/classifier/regions/*.fasta` and `outputs/classifier/validation/*.fasta`, and the frozen
    NCBI snapshots.

## 2. External tools are called, not vendored

No third-party source tree is vendored here. Every program below is obtained from its own
upstream and is either invoked as a **separate external executable** via `subprocess` or imported
as an **installed library**. Running a GPL-licensed program as a separate process does not make
this repository's MIT-licensed code a derivative work of it, and no tool's code or binaries are
redistributed here.

| Tool | Pinned | How used | Upstream licence* |
|---|---|---|---|
| vsearch | 2.31.0 | external executable, family-coherence identities, and the workflow's step 3 searches | GPL-3.0 / BSD-2-Clause (dual) |
| barrnap | 1.10.5** | external executable, operon 16S extraction | GPL-3.0 |
| Infernal | 1.1.5 | external executable, barrnap's cmscan backend | BSD-3-Clause |
| Ribovore (`ribotyper`) | 1.0.5 | external executable, 16S structural QC | public domain (US Gov / NCBI) |
| FastANI | 1.34 | external executable, the ANI between type genomes | Apache-2.0 |
| NCBI Datasets CLI | >=18.31.0 | external executable, live pull only | NCBI public domain |
| R | 4.5.3 | interpreter, the workflow's R steps | GPL-2.0 / GPL-3.0 |
| DADA2 | 1.38.0 | imported R library, workflow step 1 family and genus call | LGPL-2 |
| Biostrings | 2.78.0 | imported R library, sequence I/O in workflow step 1 | Artistic-2.0 |
| Unassigner | 1.1.0 | external executable, workflow step 2 species rule-out | GPL-2.0-or-later\*\*\* |
| SILVA SSU Ref NR99 | 138.2 | reference data, workflow step 1 training set | CC BY 4.0 |
| Biopython | 1.87 | imported library | Biopython License (BSD-like) |
| pandas | 3.0 | imported library | BSD-3-Clause |
| openpyxl | 3.1 | imported library, renders the .xlsx workbook | MIT |
| `lpsn` (conda-forge client) | >=1.0.0 | imported library, live pull only | MIT |

\* Listed for convenience. The authoritative licence for each tool is the one its upstream
project declares. Verify there before relying on this table.

\*\* The bioconda package is `barrnap=1.10.6`. The tool it ships self-reports `1.10.5`, which is
what the build version-checks. Both numbers are correct for different things. See
`environment.yml`.

\*\*\* Unassigner ships no licence file. It declares this licence in `pyproject.toml`.

Ribovore is not a conda package and is installed separately (see [`BUILDING.md`](BUILDING.md)). It
bundles its own Infernal and BLAST+, neither of which is redistributed here.

R, DADA2 and Biostrings are supplied by the reader rather than by `environment.yml`.
`workflow/README.md` names the versions and `pipeline/stage1_classify.R` records the two it runs
under into its own output.

### The patches in the article's folder

The article ran Unassigner 1.1.1 and stackebrandtcurves (commit `7f34e19`) with patches of our own, which are in
`article_v1.1.0/workflow/patches/`. The current build uses neither. A patch holds lines of the program it changes, and both
programs are under GPL-2.0-or-later, so the patches are under that licence and not under this repository's MIT licence.
[`article_v1.1.0/COPYING.GPL-2.0.txt`](article_v1.1.0/COPYING.GPL-2.0.txt) is its text.

`outputs/classifier/db/unassigner_species.fasta` is this work's own 465 records written in the
header convention `unassign` requires. It carries no Unassigner data.

## 3. Reference data and web services

- **LPSN** (https://lpsn.dsmz.de) is accessed through its API during a live pull, and a dated
  snapshot is frozen into `data/inputs/frozen/`. That snapshot **is** redistributed, under
  CC BY-SA 4.0 with attribution to the DSMZ (section 1).
- **NCBI** assembly metadata and 16S records are retrieved via NCBI Datasets and E-utilities and
  frozen the same way. Public domain.
- **SILVA is not redistributed.** No SILVA sequences or trained classifier artefacts ship here.
  Where a comparison against SILVA is reported, the release is named and the user supplies it.
- **Genome assemblies are not redistributed in this repository.** The build downloads from NCBI,
  by accession, each assembly it stages that is not already on disk, and checks it against NCBI's
  md5 checksum. The genome archive, deposited on Zenodo, holds every assembly the build stages, for
  exact, offline reproduction.

## 4. What is deliberately excluded from this repository

- The working files of the amplicon workflow. The reference files it reads do ship, under
  `outputs/classifier/`, and `ZENODO_MANIFEST.md` names them.
- `data/genomes/`, 0.5 GB of NCBI assemblies. The genome archive on Zenodo holds them (section 3),
  so hosting them here would duplicate that archive.

Release archives are built by `src/package_zenodo.sh`, which takes its inclusion set from
`git ls-files`, so local-only trees stay out.
