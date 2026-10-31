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
        "is_partial",         # the feature runs off the end of its contig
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
# Comparing the raw tokens declares 17515 false disagreements. Compare the classes.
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
)

ASSEMBLY_STATUS_RANK = {
    "Complete Genome": 0,
    "Chromosome": 1,
    "Scaffold": 2,
    "Contig": 3,
}

# ---- the novelty-hunting fallback (src/fallback.py) ---------------------------------------
# Deposited as tables, so the reason a species is or is not served per region is available without
# re-running anything. Both carry every candidate, admitted or not, each with its reason: a
# fallback that is quietly short about the species it cannot serve is the gap it was built to
# close, moved one level down.

FALLBACK_POOL = schema(
    "fallback_pool",
    columns=[
        "lpsn_id",           # the abstaining code this candidate would serve
        "name",
        "source",            # lpsn_partial | genome_frag
        "accession",         # the 16S accession, or the assembly the fragment came from
        "locus",             # '' for lpsn_partial; the barrnap locus for genome_frag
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
