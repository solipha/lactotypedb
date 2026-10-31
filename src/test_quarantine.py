"""Tests for the shared genome-quarantine gate (src/quarantine.py).

Proves: (1) the light self-contained accession-core rule AGREES with the canonical
lib.accession_core across a battery, so it cannot silently diverge; (2) GCA/GCF twins and later
versions of a quarantined assembly are all caught; (3) a malformed id and a missing list HARD-FAIL
(never a silent skip / silent empty); (4) non-vacuity on real data, where the quarantine list of the
database release this repository carries still flags the known E. coli-contaminated genome, so this
is not a check that passes regardless. The release's list is read, rather than the active snapshot's,
because a new snapshot has no list until its emit step has run.

Run: pytest src/test_quarantine.py
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib
import quarantine as q
import version

REAL = os.path.join(os.path.dirname(HERE), version.OUTPUT_ROOT, "tables", "qc_contaminated_genomes.csv")
TUJIORUM = "GCF_012641185.1"  # the E. coli-contaminated "Levilactobacillus tujiorum" type genome


def test_core_agrees_with_lib():
    for acc in ["GCA_000014425.1", "GCF_000014425.1", "GCF_012641185.1", "GCF_012641185.2",
                "GCF_000159435.1", "GCA_051712885.1", "GCF_009495475.1"]:
        assert q.accession_core(acc) == lib.accession_core(acc), acc


def test_core_rejects_malformed():
    for bad in ["", "GCF_12345", "banana", "GCF_012641185", " GCF_012641185.1", 12345]:
        with pytest.raises(q.AccessionError):
            q.accession_core(bad)


def test_twin_and_version_caught():
    cores = {"012641185"}
    assert q.is_quarantined("GCF_012641185.1", cores)
    assert q.is_quarantined("GCA_012641185.1", cores)   # GCA twin shares the contamination
    assert q.is_quarantined("GCF_012641185.2", cores)   # a later version, same assembly
    assert not q.is_quarantined("GCF_000000000.1", cores)
    assert not q.is_quarantined("MT254819.1", cores)     # a 16S accession is not an ASSEMBLY


def test_pair_and_partition():
    cores = {"012641185"}
    assert q.pair_quarantined("GCF_000000001.1", "GCF_012641185.1", cores)
    assert not q.pair_quarantined("GCF_000000001.1", "GCF_000000002.1", cores)
    kept, dropped = q.partition(["GCF_000000001.1", "GCA_012641185.1"], cores)
    assert kept == ["GCF_000000001.1"] and dropped == ["GCA_012641185.1"]


def test_load_real_list_nonvacuous():
    # The build-produced list must exist, be non-empty, and CONTAIN the known contaminated genome.
    # If tujiorum is ever legitimately re-assembled clean upstream, swap this fixture; until then
    # its absence here means the gate has silently stopped flagging the known E. coli case.
    cores = q.load_quarantine(REAL)
    assert len(cores) >= 1, "quarantine list is empty -- gate may have silently no-opped"
    assert lib.accession_core(TUJIORUM) in cores, "gate no longer flags the known E. coli genome"


def test_missing_file_hard_fails(tmp_path):
    with pytest.raises(FileNotFoundError):
        q.load_quarantine(str(tmp_path / "nope.csv"))


def test_malformed_list_raises(tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("accession,x\nNOTANACCESSION,1\n")
    with pytest.raises(q.AccessionError):
        q.load_quarantine(str(bad))


def test_missing_column_raises(tmp_path):
    bad = tmp_path / "nocol.csv"
    bad.write_text("genome,x\nGCF_000159435.1,1\n")
    with pytest.raises(ValueError):
        q.load_quarantine(str(bad))
