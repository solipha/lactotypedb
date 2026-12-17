#!/usr/bin/env python3
"""Every table's columns, declared before any data exists, so an empty table keeps its header.

Each schema's `key` is asserted unique at write time and is the total sort order, so the
artefact does not depend on the order rows happened to be built in.
"""

from __future__ import annotations

from lib import schema

CODES = schema(
    "codes",
    columns=[
        "lpsn_id",            # the key. A species name is not a key, not even inside LPSN.
        "name",
        "rank",               # species | subspecies
        "genus",
        "species_epithet",
        "subspecies_epithet",
        "is_autonym",         # species_epithet == subspecies_epithet, structural
        "alias_lpsn_id",      # the parent species collapsed into this autonym, if any
        "alias_name",
        "lpsn_status",
        "nomenclatural_status",
        "type_strain_names",  # ';'-joined, sorted
        "lpsn_16s_accession", # from `molecules`; '' where LPSN publishes none
    ],
    key=["lpsn_id"],
)

SYNONYMS = schema(
    "synonyms",
    columns=[
        "syn_lpsn_id",
        "syn_name",
        "syn_status_kind",
        "correct_lpsn_id",
        "correct_name",
        "relation",           # homotypic | heterotypic | undetermined | out_of_family
        "hops",               # transitive steps to the correct name
        "shared_type_strains",
    ],
    key=["syn_lpsn_id"],
)

ASSEMBLIES = schema(
    "assemblies",
    columns=[
        "accession",          # the key, as NCBI reports it (GCF where a RefSeq record exists)
        "accession_core",     # GCA/GCF of one assembly share this
        "genbank_accession",
        "refseq_accession",
        "organism_raw",
        "parsed_name",        # structural parse; '' where the organism is not a binomial
        "taxid",
        "species_taxid",
        "from_type_raw",      # the four-valued enum, verbatim
        "from_type_class",    # type | heterotypic_synonym_type | non_type
        "assembly_status",
        "contig_n50",
        "refseq_category",
    ],
    key=["accession"],
)

TYPE_GENOMES = schema(
    "type_genomes",
    columns=[
        "lpsn_id",
        "name",
        "accession",
        "from_type_raw",
        "filed_under_name",   # the NCBI organism name, which may be a homotypic synonym
        "filed_under_lpsn_id",
        "relation_to_name",   # self | homotypic | autonym_fold
        "checkm_completeness", # NCBI CheckM v1 (Datasets); '' where NCBI holds no value
        "checkm_contamination",
        "passes_mimag",       # true | false | unknown -- the admission gate (>=90 compl, <=5 contam)
    ],
    key=["lpsn_id", "accession"],
)

GENOME_LEDGER = schema(
    "genome_ledger",
    columns=[
        "accession",
        "label",              # type | non_type | unassigned
        "lpsn_id",            # '' when unassigned
        "name",               # '' when unassigned
        "reason",             # why this label, from a closed vocabulary
    ],
    key=["accession"],
)

GENOMES = schema(
    "genomes",
    columns=[
        "accession",
        "genbank_accession",
        "ncbi_name",             # the organism name NCBI files the assembly under
        "label",                 # type | non_type | unassigned, as in genome_ledger
        "ncbi_type_category",    # NCBI's term, assembly-type-category of its report
        "species",               # that name as a current LPSN species, '' where it is none of the family
        "closest_type_genome",
        "closest_species",       # by LPSN, '' where the database holds no such species
        "closest_ncbi_name",
        "ani",                   # to the closest type genome, NCBI's value in %
        "coverage",              # % of the assembly the alignment covers
        "type_genome_coverage",  # % of the type genome the alignment covers
        "ani_to_own_species",    # to the closest type genome of the species it is filed under
        "own_species_coverage",  # % of the assembly that alignment covers
        "ncbi_match_status",     # NCBI's term, best-match-status of its report
        "ncbi_taxonomy_check",   # NCBI's term, taxonomy-check-status: OK | Inconclusive | Failed
        "assembly_status",
    ],
    key=["accession"],
)

ANI_BETWEEN_TYPE_STRAINS = schema(
    "ani_between_type_strains",
    columns=[
        "lpsn_id_a", "name_a", "accession_a",
        "lpsn_id_b", "name_b", "accession_b",
        "ani_a_to_b",            # fastANI with a as the query, '' where it reports none
        "ani_b_to_a",
        "ani_min",               # the lower of the two, '' where one direction is missing
        "coverage_a",            # % of the fragments of a that align to b
        "coverage_b",
    ],
    key=["accession_a", "accession_b"],
)

SPECIES_BY_REGION = schema(
    "species_by_region",
    columns=[
        "species",
        "region",
        "differences",           # to the closest other species, '' where no sequence covers the region
        "closest_species",
    ],
    key=["species", "region"],
)

TYPE_STRAINS = schema(
    "type_strains",
    columns=[
        "name",
        "lpsn_id",
        "rank",
        "species",
        "type_strain",               # its culture collection numbers, as LPSN lists them
        "synonyms",
        "has_16s",                   # yes | no
        "source_16s",                # genome | lpsn_16s | refseq_nr | insdc_16s
        "accession_16s",
        "locus_16s",
        "length_16s",
        "identity_to_lpsn_16s",      # of a genome copy to the 16S record LPSN names
        "missing_16s_reason",
        "regions_recovered",         # regions of the fallback set, for a type strain without a 16S record
        "type_genome",
        "type_genome_status",
        "type_genome_category",      # NCBI's type category of it, as in genomes
        "missing_type_genome_reason",
        "closest_type_strain",       # by fastANI between the type genomes (ani_between_type_strains)
        "ani_to_closest",
        "coverage_of_type_genome",   # % of it the alignment covers
        "coverage_of_closest",
        "n_type_genomes",
        "n_other_genomes",           # assemblies NCBI files under the species, not from type material
        "n_other_genomes_ncbi_ok",   # of these, the ones whose taxonomy check is OK
        "lpsn_page",
    ],
    key=["name"],
)

REPRESENTATIVE_GENOME = schema(
    "representative_genome",
    columns=[
        "lpsn_id",
        "name",
        "accession",
        "n_type_genomes",
        "is_refseq",
        "assembly_status",
        "contig_n50",
    ],
    key=["lpsn_id"],
)

# The full, quarantine-aware ranking behind representative_genome: every admitted type genome of a
# code in policy order (sources.rank_type_genome), so a consumer can see the chosen representative and
# every fallback and why one was skipped. `selected` marks the row emitted into representative_genome;
# a `quarantined` assembly keeps its policy rank but is never selected.
TYPE_GENOME_RANKING = schema(
    "type_genome_ranking",
    columns=[
        "lpsn_id",
        "name",
        "rank",                 # position in sources.rank_type_genome order over the admitted type genomes
        "accession",
        "ncbi_type_category",   # NCBI's term, assembly-type-category of its report
        "is_refseq",
        "assembly_status",
        "contig_n50",
        "checkm_completeness",
        "checkm_contamination",
        "quarantined",          # 'true' if the assembly is distrusted for contamination
        "selected",             # 'true' for the one chosen as representative_genome
    ],
    key=["lpsn_id", "accession"],
)

INSDC_16S = schema(
    "insdc_16s",
    columns=[
        "lpsn_id",       # the code this record was fetched and verified for
        "name",
        "accession",     # the INSDC accession; the fasta is keyed by it
        "strain",        # the record's /strain qualifier, verified against LPSN type designations
        "length",
        "type_material", # 'true' if NCBI flags it type material of the species; provenance only
    ],
    key=["lpsn_id"],
)

OPERONS = schema(
    "operons",
    columns=[
        "accession",
        "locus",              # '<contig>#<ordinal>': the operon's identity on the contig,
        "extraction_method",  #   independent of who annotated it. pgap | barrnap.
        "lpsn_id",            # extraction_method is in the key because on (accession, locus)
        "name",               #   alone PGAP and barrnap give one identifier two sequences,
        "contig",             #   disagreeing on where the same operon starts and ends.
        "start",
        "end",
        "strand",
        "length",
        "n_ambiguous",
        "is_partial",         # NCBI's annotation calls the gene cut off. '' for a barrnap call, which does not say
        "sha256",
        "ribovore_class",
        "ribovore_pass",
    ],
    key=["accession", "locus", "extraction_method"],
)

DATABASE_LEDGER = schema(
    "database_ledger",
    columns=[
        "lpsn_id",           # every in-scope code appears exactly once
        "name",
        "rank",              # species | subspecies
        "status",            # represented | abstained
        "source",            # genome | lpsn_16s | refseq_nr | insdc_16s | '' (abstained)
        "source_accession",  # '' when abstained
        "length",            # '' when abstained
        "n_ambiguous",       # '' when abstained
        "reason",            # '' when represented; why not, when abstained (incl. quality shortfall)
    ],
    key=["lpsn_id"],
)

REPRESENTATIVES = schema(
    "representatives",
    columns=[
        "lpsn_id",
        "name",
        "source",             # genome | lpsn_16s
        "source_accession",   # assembly accession, or the LPSN nucleotide accession
        "locus",
        "extraction_method",
        "length",
        "n_ambiguous",        # 0 for every genome-derived copy, by policy. LPSN-published
                              #   records may carry IUPAC codes; the count is shipped, not hidden.
        "n_copies",           # 16S copies found in the source genome
        "intragenomic_spread", # max pairwise mismatch among that genome's copies, '' if n/a
        "sha256",
    ],
    key=["lpsn_id"],
)

# Closed vocabularies. `enum_value` raises on anything outside them.

# NCBI reports the same fact under two names, with two vocabularies for "no relation".
# esummary's `FromType` uses '' ; assembly_summary's `relation_to_type_material` uses 'na'.
# Comparing the raw tokens would count every such row as a disagreement, so the classes are compared.
FROM_TYPE = {
    "": "non_type",
    "assembly from type material": "type",
    "assembly designated as neotype": "type",
    "assembly from heterotypic synonym type material": "heterotypic_synonym_type",
    "not used as type": "non_type",
}

RELATION_TO_TYPE_MATERIAL = {
    "na": "non_type",
    "not used as type": "non_type",
    "assembly from type material": "type",
    "assembly designated as neotype": "type",
    "assembly from heterotypic synonym type material": "heterotypic_synonym_type",
    "assembly from synonym type material": "homotypic_synonym_type",
    "assembly from pathotype material": "non_type",
    "assembly from proxytype material": "non_type",
    "assembly designated as reftype": "non_type",
}

LPSN_STATUS_KIND = (
    "correct name",
    "synonym",
    "synonym of its species",
    "in need of a replacement",
    "orphaned subspecies",
    "misspelling",
)

LPSN_NOMENCLATURAL_STATUS = {
    "validly published under the ICNP": True,
    "validly published under the ICNP, illegitimate name": True,
    "validly published under the ICNP, conserved name": True,
    "validly published under the ICNP, belated name": True,
    "inaccurate spelling": False,
}

# Scope of the reference set: validly published, species or subspecies, and its own correct
# name. Names LPSN marks "in need of a replacement" (Lacticaseibacillus zeae and its two
# subspecies) are illegitimate and are excluded.
IN_SCOPE_STATUS_KIND = ("correct name",)

# The reason sources.classify gives type material filed under a heterotypic synonym name.
# sources.classify returns it, build.py selects the removed assemblies, the ledger rows and the probe
# verdicts by it, and checks.py includes it in three messages, so the three modules use one string.
HET_NAME_REASON = "type material filed under a heterotypic synonym name"

# The reason sources.classify gives an assembly NCBI's FromType marks as heterotypic synonym type
# material. build.py selects the enum removals by it.
HET_ENUM_REASON = "heterotypic synonym type material (NCBI enum)"

# The reason build.py gives a genome NCBI flags as type material of one name that is a genome of another type strain
# (sources.genomes_of_another_strain). genomes.py reads it for the type strain that has no genome then.
OTHER_STRAIN_REASON = "type material at NCBI, and a genome of another type strain by ANI"

LEDGER_REASON = (
    "type material for its own name",
    "type material for a homotypic synonym's correct name",
    "type material recovered by autonym fold",
    HET_ENUM_REASON,
    HET_NAME_REASON,
    "not type material",
    "organism name is not a binomial",
    "organism name has no LPSN record",
    "organism name resolves outside the family",
    "organism name resolves to a name that is out of scope",
    "type material for a name with no type strain names in LPSN",
    OTHER_STRAIN_REASON,
)

ASSEMBLY_STATUS_RANK = {
    "Complete Genome": 0,
    "Chromosome": 1,
    "Scaffold": 2,
    "Contig": 3,
}

# ---- the novelty-hunting fallback (src/fallback.py) ---------------------------------------
# Deposited as tables, so the reason a species is or is not served per region is available without
# re-running anything. Both carry every candidate, admitted or not, each with its reason.

FALLBACK_POOL = schema(
    "fallback_pool",
    columns=[
        "lpsn_id",           # the abstaining code this candidate would serve
        "name",
        "source",            # lpsn_partial | insdc_partial | genome_frag
        "accession",         # the 16S accession, or the assembly the fragment came from
        "locus",             # '' for a deposited record; the barrnap locus for genome_frag
        "length",            # '' where no bytes exist for the record
        "n_ambiguous",
        "family_best_id",    # % to the RefSeq NR_ Lactobacillaceae comparator; '' if no bytes
        "coherence",         # pass | fail | unknown | no_sequence
        "admitted",          # true | false
        "sha256",            # of the sequence bytes
        "seq_id",            # the FASTA id, '' when not admitted
        "reason",
    ],
    key=["name", "source", "accession", "locus"],
)

FALLBACK_REGIONS = schema(
    "fallback_regions",
    columns=[
        "region",
        "lpsn_id",
        "name",
        "source",
        "accession",
        "locus",
        "seq_id",
        "insert_len",        # '' where no complete region was extracted
        "ref_n",             # reference sequences yielding this region under the same rule
        "ref_min",           # the admission window, derived from the reference on this run
        "ref_max",
        "fwd_match",         # Exact | Complete, 1 mismatch | unmatched
        "rev_match",         # ... | not_run | below_min_insert_len
        "admitted",          # true | false
        "n_identical_reference_species",  # 0 means the insert adds a distinguishable sequence
        "sha256",
        "reason",
    ],
    key=["region", "name", "source", "accession", "locus"],
)

# What each column of the main tables holds, in words for a reader. genomes.py writes it into the README.md
# of the release, and stops where a column has no text.
COLUMN_TEXT = {
    "type_strains": {
        "name": "the correct name in LPSN",
        "lpsn_id": "its record number in LPSN",
        "rank": "species or subspecies",
        "species": "the species it belongs to, under the current genus",
        "type_strain": "the numbers of the type strain in culture collections, as LPSN lists them",
        "synonyms": "other names of the same species or subspecies in LPSN that are not correct names",
        "has_16s": "whether the database holds a 16S rRNA gene sequence of it",
        "source_16s": "where the sequence comes from: `genome` (a type genome), `lpsn_16s` (the record LPSN names), "
                      "`refseq_nr` (an NCBI RefSeq 16S record) or `insdc_16s` (another public record of the type strain)",
        "accession_16s": "the accession of that genome or record",
        "locus_16s": "which copy of the gene it is: the contig, and the number of the copy on it. tables/operons.csv has "
                     "the coordinates",
        "length_16s": "its length in nt",
        "identity_to_lpsn_16s": "for a sequence from a genome, its identity in % to the 16S record that LPSN names for "
                                "the type strain. A base the record leaves open (N) counts as no difference. Empty where "
                                "LPSN names none, or one below 1,000 nt or above 2,000 nt, such as a whole genome",
        "missing_16s_reason": "why there is no sequence",
        "regions_recovered": "for a type strain without a sequence, the amplicon regions recovered for it, which are in "
                             "regions/fallback/",
        "type_genome": "the genome that represents the type strain. The 16S sequence can come from another genome or from a "
                       "16S record of the strain, where this one holds no usable copy",
        "type_genome_status": "its assembly level at NCBI",
        "type_genome_category": "NCBI's type category of it: `type`, `neotype`, or `suspected-type` where NCBI doubts it",
        "missing_type_genome_reason": "why no genome represents it. For a genome below the CheckM limits, its completeness "
                                      "and contamination in brackets",
        "closest_type_strain": "the type strain with the highest ANI to it, by fastANI in both directions. Empty where no "
                               "genome represents the type strain, so it was not compared, and where fastANI reports "
                               "no pair in both directions, so no compared type genome is close",
        "ani_to_closest": "that ANI in %, the lower of the two directions",
        "coverage_of_type_genome": "the part of its own genome that aligns, in %",
        "coverage_of_closest": "the part of the other genome that aligns, in %",
        "n_type_genomes": "its type genomes at NCBI, also those not admitted",
        "n_other_genomes": "the other genomes NCBI files under the species. On a subspecies row, of the whole species",
        "n_other_genomes_ncbi_ok": "of these, the ones whose taxonomy check at NCBI is OK",
        "lpsn_page": "its page in LPSN",
    },
    "genomes": {
        "accession": "the assembly, the RefSeq accession where there is one",
        "genbank_accession": "its GenBank accession",
        "ncbi_name": "the name NCBI files it under",
        "label": "`type` (a genome of the type strain), `non_type`, or `unassigned` (the NCBI name is no species of the database). "
                 "tables/genome_ledger.csv gives the reason",
        "ncbi_type_category": "NCBI's category of an assembly from type material, such as `type`, `neotype`, `synonym` or "
                              "`suspected-type`. Empty for all others",
        "species": "the NCBI name as the current LPSN species, whatever the ANI says",
        "closest_type_genome": "the type genome NCBI finds closest. For a genome that is itself from type material, the "
                               "closest other one, so a species with a single type genome shows another species here",
        "closest_species": "the LPSN species NCBI files that type genome under. Empty where the database holds no such species",
        "closest_ncbi_name": "its species name at NCBI",
        "ani": "the ANI to it in %",
        "coverage": "the part of the assembly that aligns, in %",
        "type_genome_coverage": "the part of the type genome that aligns, in %",
        "ani_to_own_species": "the ANI to the closest type genome of the species NCBI files it under",
        "own_species_coverage": "the part of the assembly that aligns to that one, in %",
        "ncbi_match_status": "NCBI's term for the result (best-match-status)",
        "ncbi_taxonomy_check": "NCBI's check of the name: `OK`, `Inconclusive` or `Failed`",
        "assembly_status": "the assembly level at NCBI",
    },
    "ani_between_type_strains": {
        "lpsn_id_a": "LPSN record number of the first type strain", "name_a": "its name", "accession_a": "its type genome",
        "lpsn_id_b": "LPSN record number of the second type strain", "name_b": "its name", "accession_b": "its type genome",
        "ani_a_to_b": "ANI in % with the first genome as the query. Empty where fastANI reports none",
        "ani_b_to_a": "ANI in % with the second genome as the query",
        "ani_min": "the lower of the two. Empty where one direction is missing",
        "coverage_a": "the part of the first genome that aligns, in %",
        "coverage_b": "the part of the second genome that aligns, in %",
    },
    "species_by_region": {
        "species": "the species",
        "region": "the amplicon region, without its primers",
        "differences": "the number of positions at which its type strain differs there from the closest other species, with "
                       "an ambiguous base counted as no difference. 0 means that nothing in the region tells the two apart. "
                       "Empty where the species was not compared, because its sequence begins or ends inside the region, or "
                       "differs from a primer of the region at more than one position",
        "closest_species": "the species at that number of differences",
    },
}
