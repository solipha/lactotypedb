# Changelog

## v1.2.0

LPSN, NCBI and INSDC data accessed on **16 December 2026**. The version in the published article is v1.1.0,
with data accessed on **11 July 2026**. It stays available, unchanged, at its tag and its Zenodo record, and
in [`article_v1.1.0/`](article_v1.1.0/README.md).

### Species added and removed since v1.1.0

| | v1.1.0 | v1.2.0 |
|---|---|---|
| Released | 31 October 2026 | 17 December 2026 |
| LPSN and NCBI data accessed | 11 July 2026 | 16 December 2026 |
| Species | 441 | 445 |
| Type strains | 467 | 471 |

- **Species added (4):** *Lacticaseibacillus boliensis*, *Latilactobacillus parafuchuensis*, *Ligilactobacillus qiyongi*, *Ligilactobacillus zhujuni*
- **Species removed (0):** none
- **Species renamed (1):** *Lactobacillus rhamnosus* is now *Lacticaseibacillus rhamnosus*
- **Other changes of names and subspecies (2):** *Lactobacillus futsaii* subsp. *chongqingensis* is now *Companilactobacillus futsaii* subsp. *chongqingensis*, *Companilactobacillus futsaii* is now *Companilactobacillus futsaii* subsp. *futsaii*

**Two things changed between these versions, and this page keeps them apart: the data at LPSN and NCBI, and the code.** To
separate them, the code of both versions was run on the data of both dates, and the source records of July and December were
compared.

| | v1.1.0 | v1.2.0 | from newer data | from fixes |
|---|---|---|---|---|
| Type strains / species | 467 / 441 | 471 / 445 | +4 / +4 | none |
| With a 16S sequence | 460 / 434 | 465 / 439 | +5 / +5 | none |
| 16S sequences that changed | | 13 | 8 | 4 |
| Type strains with a type genome | 433 | 434 | +2 | -1 |
| Type strains with another type genome | | 7 | 5 | 2 |
| Genome assemblies listed | 19,916 | 22,610 | +2,694 | none |

One sequence changed for neither reason. In *Limosilactobacillus reuteri* subsp. *suis* the ends of the gene moved by 8
and 6 nt, and no base differs. v1.1.0 held RefSeq's annotation of this genome. The build now reads the file that lies beside
the genome at NCBI, which is the submitter's annotation.

`outputs/v1.2.0/changelog_v1.2.0.csv` lists every type strain with what changed in its 16S sequence. A name that LPSN
changed reads `renamed` there.

### Changed at LPSN and NCBI since July

These are no corrections. v1.1.0 was right for the data of its date.

The new species and the names that changed are listed above. LPSN now holds *Companilactobacillus futsaii* as two subspecies.

| Type strain | What changed at the source | What follows here |
|---|---|---|
| *Apilactobacillus apinorum* | NCBI now flags the genome GCF_946888465.1 as type material | another type genome, 16S 1,446 to 1,574 nt |
| *Companilactobacillus futsaii* subsp. *chongqingensis* | NCBI now flags GCF_015566135.1 as type material, under the new name | its first type genome, 16S 1,559 to 1,567 nt |
| *Lactobacillus helsingborgensis* | NCBI now flags GCF_000970855.1 as type material | its first type genome, 16S 1,438 to 1,566 nt |
| *Lactobacillus kullabergensis* | NCBI now flags GCF_000967195.1 as type material | another type genome, 16S 1,438 to 1,566 nt |
| *Lactobacillus kimbladii*, *L. melliventris* | NCBI now flags GCF_000970755.1 and GCF_000970775.1 as type material | another type genome, the same 16S |
| *Lactiplantibacillus plantarum* | the genome GCF_062070558.1 is new at NCBI | another type genome, the same 16S |
| *Apilactobacillus nanyangensis*, *Levilactobacillus andaensis*, *Levilactobacillus bambusae*, *Loigolactobacillus binensis* | NCBI annotated their genomes again in August and September 2026 and found a eukaryotic rRNA gene in each | the genome is set aside as a whole. The 16S comes from the record of the type strain and is 48 to 170 nt shorter. The first three have no type genome any more |
| *Lactobacillus nasalidis* | NCBI's contamination value of its genome rose from 4.62% to 5.56% | above the limit of 5%, so it has no type genome any more |
| *Lactiplantibacillus carotarum* | LPSN names another 16S record | its first 16S sequence |
| *Limosilactobacillus reuteri* subsp. *peregrinus* | the RefSeq record NR_203261.1 is new at NCBI | the same 16S sequence, from this record |

### New

- `type_strains.csv`, one row per type strain with everything the database holds on it, and `genomes.csv`, every
  genome of the family at NCBI with NCBI's ANI and coverage to its closest type genome.
- `species_by_region.csv`: how many positions separate each species from the closest other one in each of the nine
  amplicon regions.
- `tables/ani_between_type_strains.csv`: fastANI between the 434 type genomes, with coverage.
- A README beside the tables that describes every column of the main ones, and a workbook with the same tables and
  column names.
- The 16S sequences in the form that DADA2 `assignSpecies` reads. In `lactotypedb.fasta` and in `regions/` the names are
  written with `_`, so that BLAST and vsearch show them whole.
- Amplicon regions for type strains without a full 16S sequence: 38 of 54, in place of 32. Shorter public records of the
  type strain now serve here, which have been public since 2022 and 2023.
- One command updates the amplicon workflow to a database you rebuilt, and one command installs its tools. Unassigner comes
  from bioconda without a patch, because the vsearch in use no longer has the error it worked around. The tables stay the same.
- A rebuild takes about 9 minutes in place of 37.
- `article_v1.1.0/`: the database, source data, scripts and scoring table of the article, kept apart from the current ones and
  not updated.

### Fixed

In the database. These apply to v1.1.0 as well.

- **Four 16S sequences come from another source.**

  | Type strain | v1.1.0 | v1.2.0 | Reason |
  |---|---|---|---|
  | *Amylolactobacillus amylotrophicus* | GCF_001434555.1 | NR_042511.1 | the genome is one of *A. amylophilus* (99.99% ANI). The type strain has no type genome now |
  | *Companilactobacillus nodensis* | GCF_000615905.1 | GCF_001435555.1 | the better assembly |
  | *Lactobacillus delbrueckii* subsp. *delbrueckii* | GCF_006740305.1 | GCF_001908495.1 | the other three genomes of the type strain agree with each other and not with it |
  | *Weissella bombi* | GCF_005405505.1 | LK054487.1 | the assembly lacks 74 nt of the gene |

- **The choice of a type genome reads NCBI's ANI report.** A genome that lies closest to another type strain comes last, and one that
  agrees with a genome of another type strain at 99.9% ANI or more is not used.
- **A contamination of 0% counts as tested.** NCBI leaves this value out, and 128 type genomes read as untested.
- **A genome copy that lacks 20 or more consecutive nt** of the type strain's LPSN record is not used.
- **`identity_to_lpsn_16s`.** A base that an old record leaves open is no difference any more, so *Lactobacillus acidophilus* reads
  99.81% in place of 97.32%. The LPSN records of 11 type subspecies, such as *Lacticaseibacillus paracasei* subsp. *paracasei*, are found.
- **An assembly gap in a 16S locus** no longer sets a genome aside. GCF_009495475.1 (*Lentilactobacillus buchneri*) is in use again.
- **`is_partial` in `tables/operons.csv`** is empty for genes that barrnap found, because barrnap does not report it.

[`BUILDING.md`](BUILDING.md#how-a-16s-sequence-is-chosen) gives the rules.

When you update it (no data of v1.1.0 were affected):

- The fetch could take the 16S record of another species, because it went by a strain code alone and such codes recur between
  species. It also passed over records that give the strain as `type strain: DSM 1234` or `DSM 1234 strain X1`.
- A download that was cut off, or answered with an error page, could count as complete. Each one is now compared with what
  the server announced, and a snapshot that is not whole is not built.
- Several checks stopped a build where LPSN or NCBI no longer held a certain flaw, such as a name listed twice.
- A fetch that ran past midnight UTC left its data in two dated folders, and a build could read annotation files left by
  a build of another date.

In the amplicon workflow:

- **The result names every species a variant fits.** It gave only their number.
- **It can be updated.** Several scripts stopped unless the database held exactly 460 sequences, and the
  search index of the old reference stayed in use, so a variant could get a wrong name.
- **Primers left on, or a wrong `--region`, stop the run.** Both changed the result without a message. Names such as
  `ASV1;size=100;`, files saved on Windows and small letters are read.
- **Step 3 compares a variant over its whole length.** A 16S copy that is cut off inside the region, or that holds ambiguous
  bases (N, R, Y and the others), no longer withdraws a variant it does not match. A run can return more candidates than
  before. In a survey of 11,612 variants it returned 31 more, and no species, genus or family call changed. A variant that holds an N
  stops the run.
- **The 16S sequences of further genomes.** 55 copies from 46 genomes leave the set, because the assembly lost,
  repeated or joined a stretch of the gene (`outputs/classifier/validation/conspecifics_left_out.tsv`). Each header now
  names the closest species by NCBI's ANI, so 673 sequences now read *Lactiplantibacillus plantarum* in place of *L. argentoratensis*.
- Two runs in one folder, another number of `--chunks`, and a data set without *Lactobacillaceae* no longer mix or stop
  the results.

### Left out

Tables that repeated others: `deliverables_summary.csv`, and in `tables/` `ani_coherence_type_genomes`,
`database_universe_accounting`, `database_universe_counts` and `operon_concordance`. Their values are in
`type_strains.csv` and `tables/ani_type_genome_pairs.csv`. The article's benchmark, comparisons and food studies are in
`article_v1.1.0/`.

### Known limitations

- A genome sequence is tested against the type strain's LPSN record for a lost stretch alone. Other differences are
  shown as `identity_to_lpsn_16s` and not judged. Four sequences lie below 98.65%: those of *Periweissella cryptocerci*
  (94.75%, whose genome holds seven copies that differ by up to 172 nt), *Lactobacillus psittaci*, *Lactobacillus
  gigeriorum* and *Lacticaseibacillus thailandensis*.
- A genome can hold several different copies of the 16S gene, as in 73 of the 388 type strains represented by a genome.
  The first on the chromosome is taken, which is not always the most typical one. In 43 of them another copy is more
  typical, and differs from the one taken by 1 to 6 nt. For *L. delbrueckii* subsp. *delbrueckii* it is 4 nt.
- 32 type strains are represented by a 16S copy that barrnap found where NCBI's annotation gives no complete one. NCBI marks 31 of
  these genes as cut off at the end of a contig. They hold 1,401 nt or more, and 24 of the 32 begin inside V1-V2.
- *Leuconostoc falkenbergense* has two type genomes at 99.5% ANI. The order of choice takes GCF_029823155.1, and the LPSN record of the
  type strain (HM443956) fits the other one, GCF_014634805.1. Their 16S sequences differ by one base.
- The LPSN record of *Pediococcus siamensis* (AB258357.1) has 20 or 21 other bases and 13 gaps against the four copies of
  the type strain's genome GCF_047220215.1. That genome fails the CheckM limits, so the record stays.
- 12 type strains are represented by a genome NCBI calls `suspected-type` (column `type_genome_category`), because it does not
  match the others of its strain or could not be checked. Six of them have further genomes, which agree with it at 99.7% ANI
  or more. The other six have no second genome to compare.
- 21 type strains have genomes that all fail the CheckM limits (90% complete, 5% contamination) and so no type
  genome here, *Lacticaseibacillus casei* among them.
- The test for foreign genes sets aside GCF_001189855.1 (*L. delbrueckii* subsp. *indicus*), where a piece of the strain's
  own gene is joined to a sequencing adapter. Another genome represents the strain. The test does not find a 16S gene
  from another genus of the family. Three type genomes in use hold pieces of one: those of *Lactobacillus equicursoris*,
  *Paralactobacillus selangorensis* and *Secundilactobacillus yichangensis*. Their 16S sequences in the database are their
  own.
- The amplicon workflow names *Lacticaseibacillus paracasei* at no region. At V6, about 60 nt, step 1 does not place 48 of
  461 type strains in the family.
- *Lacticaseibacillus zeae* is left out, because LPSN marks the name as illegitimate.
- Five of the 22,610 genomes have no ANI value in NCBI's report.
- The 16S sequences of further genomes come from a search of July 2026. Genomes released since are in `genomes.csv`
  and not in that set.

## v1.1.0 and v1.0.0

[`article_v1.1.0/CHANGELOG.md`](article_v1.1.0/CHANGELOG.md), as it stands in tag v1.1.0.
