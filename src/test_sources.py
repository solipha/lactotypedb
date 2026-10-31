"""Tests of sources.py: the autonym fold in classify, and the parse of NCBI's Organism string.

The fixtures are the frozen 2026-07-11 LPSN index and copies of real assembly records from the same
snapshot, so sources.classify receives the shape build.py passes it.

Run: bash src/run.sh test
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import schemas  # noqa: E402
import sources  # noqa: E402

SNAP = os.path.join(os.path.dirname(HERE), "data", "inputs", "frozen", "2026-07-11")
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
