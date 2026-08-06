# Zenodo deposit

What is on Zenodo for LactoTypeDB v1.0.0, what is in the GitHub repository, and why each artefact
is where it is.

## DOI

Version DOI of v1.0.0: `10.5281/zenodo.20673517`. `CITATION.cff` carries it. Zenodo also mints an
all-versions DOI, which resolves to the latest version; cite the version DOI to pin this archive.

## On Zenodo

    lactotypedb-v1.0.0-source.tar.gz    the repository at v1.0.0: the build pipeline, the frozen
                                        source snapshot (LPSN, NCBI metadata, 16S, PGAP), the
                                        deposited outputs/v1.0.0/, the amplicon workflow under
                                        workflow/, and the classifier-format reference files.
    lactotypedb-v1.0.0-genomes.tar.gz   the 829 type-strain genome assemblies the build reads
                                        (data/genomes/), 539 MB.
    lactotypedb-v1.0.0-scoring-table.tsv  the 220 scored cells behind Table S9 of the article, one
                                        row per combination of classifier, reference, configuration,
                                        region and query set.
    README_SCORING_TABLE.md             the column keys, the four-category definition and the
                                        scoring rule of that table.
    README_REPRODUCE.md                 the offline reproduction procedure.
    SHA256SUMS.txt                      sha256 of the two archives and the scoring table.

The genomes are deposited because a fresh re-fetch by accession is not guaranteed byte-identical.
GenBank assemblies are revised in place. Every other input the build reads is in the repository.

`outputs/v1.0.0/` holds the FASTA of 460 records, 19 tables, the 20 files of the per-region
second-pass screen, `deliverables_summary.csv`, `changelog_v1.0.0.csv`, and `RUN.json`, which
records a sha256 for each of those 42 outputs and for every frozen source file.

## Counting the genome assemblies

829, the row count of `outputs/v1.0.0/tables/type_genomes.csv` and the number the article
reports. Three ways of counting the archive give three answers, and only one answers the question:

- 832 counts directory entries, one of which is a `.fna.fai` index rather than an assembly.
- 831 counts sequence files. Two assemblies are staged under both their GenBank and their RefSeq
  accession, so each of those is one assembly.
- 749 counts only `.fna`. The other 82 are `.fna.gz`, which fastANI reads directly.

The count is taken on the numeric accession core. Keying it on the file name or on a single
extension counts files, and the three numbers above are what that produces.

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

`lactotypedb-v1.0.0-scoring-table.tsv` is deposited beside the archives rather than inside them. It
is a benchmark result rather than a build input, so a reader checking a reported number reads it
without extracting 8 MB, and the deterministic build's byte-identity check does not read it at all.
The classifier that produced it is a separate project, and the table is the one artefact of that
project the article's Data availability statement names.

## What ships from `outputs/classifier/`

That directory belongs to the classifier, a separate project. Four things ship from it because a
reader cannot run the workflow or its tests without them. The rest is that project's scratch and
stays out.

`db/unassigner_species.fasta` is the step-2 reference the article names. It holds the same 460
records and the same 454 distinct sequences as `outputs/v1.0.0/lactotypedb.fasta`, verified on the
bytes. Only the header differs. The release carries pipe-delimited metadata
(`>Genus species|lpsn=...|acc=...`), and Unassigner requires `>accession<TAB>Genus species`. The
two files are one sequence set in two header conventions.

`canonical_species.tsv` maps each of the 460 accessions to its canonical species binomial, which is
what folds them to 434 species and applies the disclosed *rhamnosus* rename.

`validation/family_conspecifics.fasta` is the non-type conspecific set step 3 screens against.

`regions/` is the trimragged output `src/test_fallback.py` compares its own extraction against, 27
files, three per region. Without it that comparison makes zero comparisons and the suite still
exits 0, so a missing directory produces the same exit status as a successful comparison.

## The per-region second-pass screen

Seven type strains carry no full-length type-anchored 16S rRNA gene sequence, so a query read from
one of those species matches nothing in the reference and reads as novel. A full-length sequence
does not exist for them, but a complete primer-flanked insert often does. `src/fallback.py` deposits
those inserts.

    regions/fallback_pool.fasta       the candidate sequences.
    regions/reference/<REGION>.fasta  the deposited reference cut by the same rule, which is the
                                      comparison set and the source of each region's admission window.
    regions/fallback/<REGION>.fasta   the abstaining strains' inserts for that region.
    regions/README.md                 the extraction and admission rules, generated with the artefact.
    tables/fallback_pool.csv          one row per candidate, carrying why it was admitted or not.
    tables/fallback_regions.csv       one row per candidate-region.

On this build: 69 candidates across the 7 abstaining strains, 64 passing the family-coherence
screen the reference itself uses, and 57 inserts admitted across the nine regions. That fills 32 of
the 63 species-by-region cells, covering 5 of the 7 strains.

It is a second-pass screen and never part of the reference. Screen a read against the reference
first, and only where that returns novel screen it against the matching `fallback/<REGION>.fasta`.
Do not concatenate these files into the reference. Their members failed the reference's own
admission gates, and a region insert is not a full-length type-strain sequence.
`fallback_never_in_reference` enforces the separation on every build. `regions/README.md` states
the rules and `README.md` explains how to use the files.

## Building the archives

`bash src/package_zenodo.sh` writes the source archive from everything git tracks. Member order,
ownership and mtime are pinned and gzip is called with `-n`, so the archive is a function of the
repository content and two builds of the same content are byte-identical. The script also names the
two classifier-format reference files explicitly. Both are tracked, so naming them adds nothing to
the inclusion set. It is kept because the script exits non-zero when either file is missing.

The genomes archive is built once from `data/genomes/` and rebuilt only when a staged assembly
changes.

## Also in the GitHub repository

The build pipeline (`src/`), the amplicon workflow (`workflow/`), the guards (`validation/`), the
deposited database (`outputs/v1.0.0/`) and the frozen source snapshot (`data/inputs/frozen/`) are
in both places: in the archive so the deposit reproduces offline on its own, and in the repository
so they can be read and diffed without downloading 539 MB. The frozen snapshot ships rather than
being re-fetched, because LPSN and NCBI are live services whose responses move.

## Not in this deposit

Genome assemblies are on Zenodo rather than GitHub. SILVA is not redistributed. The classifier's
working tree stays out of both, carrying derived tables and internal working notes. The
orchestrator it contains ships as `workflow/`, parameterised so a clone runs without editing.
