"""Tests of sources.py: the autonym fold in classify, the parse of NCBI's Organism string, the order of type genomes,
and the 16S record LPSN names.

The fixtures are the frozen 2026-07-11 LPSN index and copies of real assembly records from the same
snapshot, so sources.classify receives the shape build.py passes it.

Run: bash src/run.sh test
"""
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib  # noqa: E402
import schemas  # noqa: E402
import sources  # noqa: E402

SNAP = os.path.join(os.path.dirname(HERE), "article_v1.1.0", "source_data_2026-07-11")
AVIARIUS = "GCF_001436315.1"  # filed as Ligilactobacillus aviarius subsp. aviarius DSM 20655
WJ = "GCF_001932615.1"        # type material filed under Weissella jogaejeotgali


@pytest.fixture(scope="module")
def idx():
    return sources.LpsnIndex(sources.load_lpsn(os.path.join(SNAP, "lpsn", "lpsn_raw.json")))


@pytest.fixture(scope="module")
def asm():
    path = os.path.join(SNAP, "ncbi_assembly", "assembly_raw.json")
    return {a["AssemblyAccession"]: a for a in sources.load_assemblies(path)}


def _code(idx, name):
    return idx.lookup_name(name)[1]


def test_autonym_fold_onto_the_correct_name_is_type(idx, asm):
    ids, cid, how = idx.lookup_name("Ligilactobacillus aviarius subsp. aviarius")
    assert how == "autonym_fold" and cid in ids
    v = sources.classify(asm[AVIARIUS], idx)
    assert (v.label, v.reason, v.lpsn_id, v.relation) == (
        "type", "type material recovered by autonym fold", cid, "autonym_fold")


def test_autonym_fold_onto_a_heterotypic_synonym_is_removed(idx, asm):
    # LPSN holds no record of this trinomial, so the lookup folds it onto Weissella jogaejeotgali, a
    # heterotypic synonym of Weissella thailandensis. The type strain of the synonym is another
    # strain, so the assembly is not type material of the correct name.
    form = "Weissella jogaejeotgali subsp. jogaejeotgali"
    ids, cid, how = idx.lookup_name(form)
    assert how == "autonym_fold" and cid not in ids
    assert cid == _code(idx, "Weissella thailandensis")
    v = sources.classify(dict(asm[WJ], Organism=form), idx)
    assert (v.label, v.reason, v.lpsn_id, v.relation) == (
        "non_type", schemas.HET_NAME_REASON, cid, "heterotypic")


def test_type_material_filed_under_a_heterotypic_synonym_is_removed(idx, asm):
    v = sources.classify(asm[WJ], idx)
    assert (v.label, v.reason, v.lpsn_id) == ("non_type", schemas.HET_NAME_REASON, _code(idx, "Weissella thailandensis"))


def test_a_chain_of_synonyms_is_followed_to_its_end(idx):
    hops = {i: idx._fixpoint(i) for i in idx.recs}
    chain = next(i for i, (_end, n) in hops.items() if n >= 2)
    assert hops[hops[chain][0]] == (hops[chain][0], 0)


def test_autonym_fold_onto_a_homotypic_synonym_is_type(idx, asm):
    # Lactobacillus brevis is the basonym of Levilactobacillus brevis, so the two share a type strain.
    form = "Lactobacillus brevis subsp. brevis"
    ids, cid, how = idx.lookup_name(form)
    assert how == "autonym_fold" and cid not in ids
    assert cid == _code(idx, "Levilactobacillus brevis")
    v = sources.classify(dict(asm[WJ], Organism=form), idx)
    assert (v.label, v.reason, v.lpsn_id, v.relation) == (
        "type", "type material for a homotypic synonym's correct name", cid, "homotypic")


@pytest.mark.parametrize("organism, name", [
    ("Lactiplantibacillus plantarum WCFS1 (firmicutes)", "Lactiplantibacillus plantarum"),
    ("Ligilactobacillus aviarius subsp. aviarius DSM 20655", "Ligilactobacillus aviarius subsp. aviarius"),
    ("Lactobacillus casei subsp. alactosus ATCC 1 (firmicutes)", "Lactobacillus casei subsp. alactosus"),
    ("Weissella jogaejeotgali", "Weissella jogaejeotgali"),
    ("Lactobacillus delbrueckii subsp.", "Lactobacillus delbrueckii"),
    ("Lactobacillaceae bacterium (firmicutes)", "Lactobacillaceae bacterium"),
    ("Candidatus Lactobacillus x", None),
    ("[Lactobacillus] timonensis", None),
    ("Lactobacillus sp. X1 (firmicutes)", None),
    ("uncultured Lactobacillus (firmicutes)", None),
    ("Lactobacillus", None),
])
def test_parse_organism(organism, name):
    assert sources.parse_organism(organism) == name


def test_a_contamination_of_zero_is_a_value(tmp_path):
    # NCBI Datasets leaves a contamination of 0 out of its answer. A genome with a completeness was tested.
    p = tmp_path / "assembly_raw.json"
    p.write_text(json.dumps([
        {"AssemblyAccession": "GCF_001435555.1", "CheckmCompleteness": "99.13", "CheckmContamination": ""},
        {"AssemblyAccession": "GCF_000000002.1", "CheckmCompleteness": "", "CheckmContamination": ""}]))
    got = [sources.passes_mimag(r["CheckmCompleteness"], r["CheckmContamination"]) for r in sources.load_assemblies(str(p))]
    assert got == ["true", "unknown"]


def test_a_type_genome_closer_to_another_type_strain_comes_last():
    # The type genomes of Lactobacillus delbrueckii subsp. delbrueckii (1), subsp. jakobsenii (2) and L. crispatus (3), each
    # with its closest other type genome in NCBI's report. NCBI calls 006740305 and 018987235 suspected-type. The first lies
    # closer to subsp. jakobsenii, the second agrees with the other genomes of its strain.
    closest = {"GCF_006740305.1": ("1", "GCA_001888925.1"), "GCF_001908495.1": ("1", "GCA_000615095.1"), "GCA_000615095.1": ("1", "GCA_001908495.1"),
               "GCF_001888925.1": ("2", "GCA_004354615.1"), "GCF_004354615.1": ("2", "GCA_001888925.1"),
               "GCF_018987235.1": ("3", "GCA_002088015.1"), "GCF_002088015.1": ("3", "GCA_018987235.1"),
               "GCF_001434555.1": ("4", "GCA_001436185.1"), "GCF_000000005.1": ("5", "no-type")}
    report = {lib.accession_core(a): {"best-match-type-assembly": b} for a, (_i, b) in closest.items()}
    astray = sources.astray_type_genomes([(a, i) for a, (i, _b) in closest.items()], report)
    assert astray == {"006740305"}                  # 001434555 has its closest in a genome the table does not hold
    assert sources.astray_type_genomes([("GCF_006740305.1", "1")], {}) == set()
    wrong = {"AssemblyAccession": "GCF_006740305.1", "AssemblyStatus": "Complete Genome", "ContigN50": "1910306",
             "CheckmCompleteness": "98.99", "CheckmContamination": "0.13"}
    right = {"AssemblyAccession": "GCF_001908495.1", "AssemblyStatus": "Chromosome", "ContigN50": "1953616",
             "CheckmCompleteness": "90.06", "CheckmContamination": "1.79"}
    assert min([wrong, right], key=lambda r: sources.rank_type_genome(r, astray)) is right
    assert min([wrong, right], key=sources.rank_type_genome) is wrong


def test_a_genome_of_another_type_strain_is_no_type_genome():
    # NCBI's values of 16 December 2026. GCF_001434555.1 is filed as Amylolactobacillus amylotrophicus (4) and is a genome of
    # A. amylophilus (5). Two subspecies of Leuconostoc mesenteroides (6, 7) are as close as type strains come.
    def row(best, ani, query, subject):
        return {"best-match-type-assembly": best, "best-match-type-ANI": ani, "best-match-type-qcoverage": query, "best-match-type-scoverage": subject}
    flagged = [("GCF_001434555.1", "4"), ("GCF_001936335.1", "5"), ("GCF_001436185.1", "5"), ("GCF_001886915.1", "6"), ("GCF_900461615.1", "7")]
    report = {"001434555": row("GCA_001936335.1", "99.99", "99.95", "96.05"), "001936335": row("GCA_001436185.1", "99.99", "96.61", "99.92"),
              "001436185": row("GCA_001936335.1", "99.99", "99.92", "96.61"), "001886915": row("GCA_900461615.1", "99.03", "90.88", "86.61"),
              "900461615": row("na", "na", "na", "na")}
    assert sources.genomes_of_another_strain(flagged, report) == {"001434555": "001936335"}
    shared = {**report, "001434555": row("GCA_001936335.1", "99.99", "1.36", "1.35")}         # one stretch in common
    assert sources.genomes_of_another_strain(flagged, shared) == {}
    alone = [f for f in flagged if f[0] != "GCF_001436185.1"]                                 # one genome each: either could be misfiled
    both = {**report, "001936335": row("GCA_001434555.1", "99.99", "96.05", "99.95")}
    assert sources.genomes_of_another_strain(alone, both) == {}


def test_the_16s_record_of_a_type_subspecies_can_stand_on_the_species_page(idx):
    cid = _code(idx, "Lacticaseibacillus paracasei")
    assert idx.recs[cid]["full_name"] == "Lacticaseibacillus paracasei subsp. paracasei"
    assert idx.lpsn_16s(cid) == "D79212"
    assert idx.lpsn_16s(_code(idx, "Lactobacillus iners")) == sources.lpsn_16s(idx.recs[_code(idx, "Lactobacillus iners")]) != ""
