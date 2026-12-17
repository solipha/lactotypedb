# LactoTypeDB v1.2.0

Built from LPSN, NCBI and INSDC data accessed on 2026-12-16. 471 type strains, 22,610 genome
assemblies. An empty cell means that there is no value.

## How well each amplicon region tells the species apart

| Region | Species compared | with a sequence of their own | with the sequence of another species |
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

The release holds 445 species. A species is left out where its 16S sequence begins or ends inside the region, as
nearly all of those left out at V1-V2 and V1-V3 do, or differs from a primer at more than one position. At V6 that is
the primer 1046R, so a study with this primer may miss them too. The comparison is between type strains. Strains of
one species differ too, so species a few positions apart can still be confused. `species_by_region.csv` names the
closest species and the number of differences.

## type_strains.csv

One row per type strain.

| Column | What it holds |
|---|---|
| `name` | the correct name in LPSN |
| `lpsn_id` | its record number in LPSN |
| `rank` | species or subspecies |
| `species` | the species it belongs to, under the current genus |
| `type_strain` | the numbers of the type strain in culture collections, as LPSN lists them |
| `synonyms` | other names of the same species or subspecies in LPSN that are not correct names |
| `has_16s` | whether the database holds a 16S rRNA gene sequence of it |
| `source_16s` | where the sequence comes from: `genome` (a type genome), `lpsn_16s` (the record LPSN names), `refseq_nr` (an NCBI RefSeq 16S record) or `insdc_16s` (another public record of the type strain) |
| `accession_16s` | the accession of that genome or record |
| `locus_16s` | which copy of the gene it is: the contig, and the number of the copy on it. tables/operons.csv has the coordinates |
| `length_16s` | its length in nt |
| `identity_to_lpsn_16s` | for a sequence from a genome, its identity in % to the 16S record that LPSN names for the type strain. A base the record leaves open (N) counts as no difference. Empty where LPSN names none, or one below 1,000 nt or above 2,000 nt, such as a whole genome |
| `missing_16s_reason` | why there is no sequence |
| `regions_recovered` | for a type strain without a sequence, the amplicon regions recovered for it, which are in regions/fallback/ |
| `type_genome` | the genome that represents the type strain. The 16S sequence can come from another genome or from a 16S record of the strain, where this one holds no usable copy |
| `type_genome_status` | its assembly level at NCBI |
| `type_genome_category` | NCBI's type category of it: `type`, `neotype`, or `suspected-type` where NCBI doubts it |
| `missing_type_genome_reason` | why no genome represents it. For a genome below the CheckM limits, its completeness and contamination in brackets |
| `closest_type_strain` | the type strain with the highest ANI to it, by fastANI in both directions. Empty where no genome represents the type strain, so it was not compared, and where fastANI reports no pair in both directions, so no compared type genome is close |
| `ani_to_closest` | that ANI in %, the lower of the two directions |
| `coverage_of_type_genome` | the part of its own genome that aligns, in % |
| `coverage_of_closest` | the part of the other genome that aligns, in % |
| `n_type_genomes` | its type genomes at NCBI, also those not admitted |
| `n_other_genomes` | the other genomes NCBI files under the species. On a subspecies row, of the whole species |
| `n_other_genomes_ncbi_ok` | of these, the ones whose taxonomy check at NCBI is OK |
| `lpsn_page` | its page in LPSN |

## genomes.csv

One row per genome assembly of the family at NCBI.

| Column | What it holds |
|---|---|
| `accession` | the assembly, the RefSeq accession where there is one |
| `genbank_accession` | its GenBank accession |
| `ncbi_name` | the name NCBI files it under |
| `label` | `type` (a genome of the type strain), `non_type`, or `unassigned` (the NCBI name is no species of the database). tables/genome_ledger.csv gives the reason |
| `ncbi_type_category` | NCBI's category of an assembly from type material, such as `type`, `neotype`, `synonym` or `suspected-type`. Empty for all others |
| `species` | the NCBI name as the current LPSN species, whatever the ANI says |
| `closest_type_genome` | the type genome NCBI finds closest. For a genome that is itself from type material, the closest other one, so a species with a single type genome shows another species here |
| `closest_species` | the LPSN species NCBI files that type genome under. Empty where the database holds no such species |
| `closest_ncbi_name` | its species name at NCBI |
| `ani` | the ANI to it in % |
| `coverage` | the part of the assembly that aligns, in % |
| `type_genome_coverage` | the part of the type genome that aligns, in % |
| `ani_to_own_species` | the ANI to the closest type genome of the species NCBI files it under |
| `own_species_coverage` | the part of the assembly that aligns to that one, in % |
| `ncbi_match_status` | NCBI's term for the result (best-match-status) |
| `ncbi_taxonomy_check` | NCBI's check of the name: `OK`, `Inconclusive` or `Failed` |
| `assembly_status` | the assembly level at NCBI |

## species_by_region.csv

One row per species and amplicon region.

| Column | What it holds |
|---|---|
| `species` | the species |
| `region` | the amplicon region, without its primers |
| `differences` | the number of positions at which its type strain differs there from the closest other species, with an ambiguous base counted as no difference. 0 means that nothing in the region tells the two apart. Empty where the species was not compared, because its sequence begins or ends inside the region, or differs from a primer of the region at more than one position |
| `closest_species` | the species at that number of differences |

## tables/ani_between_type_strains.csv

One row per pair of type genomes that fastANI 1.34 reports, at its default settings. A pair without a row shares too little of its genomes, or is too far apart, for fastANI to give a value.

| Column | What it holds |
|---|---|
| `lpsn_id_a` | LPSN record number of the first type strain |
| `name_a` | its name |
| `accession_a` | its type genome |
| `lpsn_id_b` | LPSN record number of the second type strain |
| `name_b` | its name |
| `accession_b` | its type genome |
| `ani_a_to_b` | ANI in % with the first genome as the query. Empty where fastANI reports none |
| `ani_b_to_a` | ANI in % with the second genome as the query |
| `ani_min` | the lower of the two. Empty where one direction is missing |
| `coverage_a` | the part of the first genome that aligns, in % |
| `coverage_b` | the part of the second genome that aligns, in % |
