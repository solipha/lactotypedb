# Third-party licences and redistribution notice

How LactoTypeDB relates to the third-party software and data it depends on, and why that
relationship is licence-compliant. Academic citations for the same tools are in
[`CITATIONS.md`](CITATIONS.md).

This document describes the **v1.1.0 build in this repository**. Every tool listed below is one
this build actually invokes.

## 1. This repository

- **Code** is licensed **MIT** (see [`LICENSE`](LICENSE)).
- **Data** shipped in `outputs/v1.1.0/`, `outputs/classifier/` and `data/inputs/frozen/` is
  licensed **CC BY 4.0** (see [`LICENSE-DATA`](LICENSE-DATA)), **except**:
  - **LPSN-derived nomenclature** is redistributed under **CC BY-SA 4.0** with attribution to
    the DSMZ, as LPSN requires. This covers the frozen LPSN snapshot
    (`data/inputs/frozen/*/lpsn/lpsn_raw.json`, 848 records), LPSN's selection of type-strain 16S
    accessions (`data/inputs/frozen/*/lpsn_16s/lpsn_16s.fasta`), the nomenclature columns
    carried into `outputs/v1.1.0/tables/codes.csv` and `synonyms.csv`, and the species names of
    `outputs/classifier/canonical_species.tsv`.
  - **NCBI records** (assembly metadata, and genome- and Nucleotide-derived 16S) are works of
    the U.S. Government and are in the **public domain**. This covers
    `outputs/v1.1.0/lactotypedb.fasta`, `tables/assemblies.csv`, `tables/type_genomes.csv`, the 16S
    sequence bytes in `lpsn_16s.fasta` (LPSN selected the accessions, NCBI owns the sequences),
    the 16S sequences of `outputs/classifier/db/unassigner_species.fasta`,
    `outputs/classifier/regions/*.fasta` and `outputs/classifier/validation/*.fasta`, and the frozen
    NCBI snapshots.

## 2. External tools are called, not vendored

No third-party source tree is vendored here. Every program below is obtained from its own
upstream and is either invoked as a **separate external executable** via `subprocess` or imported
as an **installed library**. Running a GPL-licensed program as a separate process does not make
this repository's MIT-licensed code a derivative work of it, and no tool's code or binaries are
redistributed here.

Two of them are installed from a patched checkout rather than unmodified. Those patches ship
here, and the subsection below states their licence position.

| Tool | Pinned | How used | Upstream licence* |
|---|---|---|---|
| vsearch | 2.31.0 | external executable, family-coherence identities, and the workflow's step 3 searches | GPL-3.0 / BSD-2-Clause (dual) |
| barrnap | 1.10.5** | external executable, operon 16S extraction | GPL-3.0 |
| Infernal | 1.1.5 | external executable, barrnap's cmscan backend | BSD-3-Clause |
| Ribovore (`ribotyper`) | 1.0.5 | external executable, 16S structural QC | public domain (US Gov / NCBI) |
| FastANI | 1.34 | external executable, ANI coherence of the type genomes of each type strain, and the ANI of the unsearched-seed sensitivity analysis | Apache-2.0 |
| NCBI Datasets CLI | >=18.31.0 | external executable, live pull only | NCBI public domain |
| R | 4.5.3 | interpreter, the workflow's R steps | GPL-2.0 / GPL-3.0 |
| DADA2 | 1.38.0 | imported R library, workflow step 1 family and genus call | LGPL-2 |
| Biostrings | 2.78.0 | imported R library, sequence I/O in workflow step 1 | Artistic-2.0 |
| DECIPHER | 3.6.0 | imported R library, IDTAXA in the method comparison | GPL-3.0 |
| Unassigner | 1.1.1, **patched** | external executable, workflow step 2 species rule-out | GPL-2.0-or-later\*\*\* |
| stackebrandtcurves | commit `7f34e19`, **patched** | external executable and imported library, the genome-to-genome campaign the conspecific set is selected from | GPL-2.0-or-later\*\*\* |
| parasail | 1.3.4 | imported library, the realignment inside the patched `unassigner/align.py` | BSD-3-Clause style (Battelle Memorial Institute) |
| SILVA SSU Ref NR99 | 138.2 | reference data, workflow step 1 training set and the chimera cross-check of the food-study worked example | free for academic use, see upstream terms |
| Biopython | 1.87 | imported library | Biopython License (BSD-like) |
| pandas | 3.0 | imported library | BSD-3-Clause |
| openpyxl | 3.1 | imported library, renders the .xlsx workbook | MIT |
| `lpsn` (PyPI client) | >=1.0.0 | imported library, live pull only | see upstream (PyPI `lpsn`) |

\* Listed for convenience. The authoritative licence for each tool is the one its upstream
project declares. Verify there before relying on this table.

\*\* The bioconda package is `barrnap=1.10.6`. The tool it ships self-reports `1.10.5`, which is
what the build version-checks. Both numbers are correct for different things. See
`environment.yml`.

\*\*\* Neither `unassigner` nor `stackebrandtcurves` ships a `LICENSE` or `COPYING` file. Each
declares its licence in `pyproject.toml`, as `license = "GPL-2.0-or-later"` with the matching OSI
classifier, and that declaration is what this table records.

Ribovore is not a conda package and is installed separately (see [`README.md`](README.md)). It
bundles its own Infernal and BLAST+, neither of which is redistributed here.

R, DADA2, Biostrings and DECIPHER are supplied by the reader rather than by `environment.yml`.
`workflow/README.md` names the versions and `pipeline/stage1_classify.R` records the two it runs
under into its own output.

### The two patched tools

`workflow/env/build_env.sh` clones `unassigner` and `stackebrandtcurves` from their own upstreams
at a pinned commit and applies one patch to each. Every hunk carries a `PATCH (LactoTypeDB)`
notice in the file it modifies, so the installed tool itself shows which lines are not
upstream's. `workflow/README.md` names the files each patch touches, and
`workflow/env/tool_bytes.tsv` records the sha256 a correctly patched build has.

The patches ship here, and neither tool's source tree does. A unified diff carries the context and
removed lines of the file it modifies, so `workflow/patches/unassigner_1.1.1_installed.patch` and
`workflow/patches/stackebrandtcurves_installed.patch` each hold lines of GPL-2.0-or-later source
alongside the added code. Both patches are modifications of GPL-2.0-or-later works and are
distributed under those terms rather than under this repository's MIT licence. Applying one
produces a modified copy of that tool, covered by that tool's own licence and not by
[`LICENSE`](LICENSE). The two superseded `*_lactotypedb.patch` files beside them stand in the same
position.

Neither patch is load-bearing for a result under the pinned tool versions. Unassigner's guards
against a vsearch regression that vsearch fixed before the version pinned here, and
`validation/guard_unassigner_patch_inert.py` shows the pristine and patched builds returning
byte-identical tables. That bears on what a reader must install to reproduce a number, not on the
licence: a modification distributed is a modification whether or not it changes an output.

`outputs/classifier/db/unassigner_species.fasta` is this work's own 460 records written in the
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

- The 16S classifier's working tree, a separate project, gitignored and not shipped. Four
  reference sets from its output directory do ship, because the amplicon workflow and its tests
  cannot run without them, and so do the five files of one sensitivity analysis, thirty-seven files
  in all. `ZENODO_MANIFEST.md` names them. The pins for the two tools that workflow calls are in
  `workflow/README.md`.
- `data/genomes/`, 1.5 GB of NCBI assemblies. The genome archive on Zenodo holds them (section 3),
  so hosting them here would duplicate that archive.

Release archives are built by `src/package_zenodo.sh`, which takes its inclusion set from
`git ls-files`, so local-only trees stay out.
