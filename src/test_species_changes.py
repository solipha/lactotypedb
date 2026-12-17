"""Tests of src/species_changes.py: what becomes of a name between two releases, on small releases with a known answer and on
the two releases this repository holds. The lines it writes must stand in CHANGELOG.md and on the front page.
Run by bash src/run.sh test."""
from __future__ import annotations

import csv
import json
import os

import pytest
import species_changes as sc
import version

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def release(folder, names, synonyms=(), accessed="2026-01-01"):
    """Write a small release and load it. names: (lpsn_id, name). synonyms: (earlier name, correct name, relation)."""
    os.makedirs(os.path.join(folder, "tables"))
    with open(os.path.join(folder, "tables", "codes.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["lpsn_id", "name", "rank"])
        w.writerows((i, n, "subspecies" if " subsp. " in n else "species") for i, n in names)
    with open(os.path.join(folder, "tables", "synonyms.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["syn_name", "correct_name", "relation"])
        w.writerows(synonyms)
    with open(os.path.join(folder, "RUN.json"), "w", encoding="utf-8") as fh:
        json.dump({"locked_snapshot_date": accessed}, fh)
    return sc.load(str(folder))


@pytest.fixture
def pair(tmp_path):
    old = release(tmp_path / "old", [("1", "Aus bus"), ("2", "Aus cus"), ("3", "Aus dus"), ("4", "Aus eus"), ("5", "Aus fus")])
    new = release(tmp_path / "new",
                  [("1", "Aus bus"), ("12", "Bus cus"), ("5", "Aus fuss"), ("13", "Aus hus"), ("14", "Aus bus subsp. ius")],
                  [("Aus cus", "Bus cus", "homotypic"), ("Aus dus", "Aus bus", "heterotypic")], "2026-06-01")
    return old, new


def test_each_kind_of_change(pair):
    old, new = pair
    changes = sc.compare(old, new)
    assert {(r["change"], r["old_name"], r["new_name"]) for r in changes} == {
        ("renamed", "Aus cus", "Bus cus"),               # another record, a homotypic synonym: one type strain
        ("renamed", "Aus fus", "Aus fuss"),              # the same record under another name
        ("united", "Aus dus", "Aus bus"),                # a heterotypic synonym: another type strain
        ("no longer listed", "Aus eus", ""),             # no link in the new release
        ("added", "", "Aus hus"),
        ("added", "", "Aus bus subsp. ius"),
    }
    sp = sc.species_level(old, new, changes)
    assert sp["added"] == ["Aus hus"]                     # a renamed species and a new subspecies are no new species
    assert sp["removed"] == ["Aus eus"]
    assert sp["renamed"] == [("Aus cus", "Bus cus"), ("Aus fus", "Aus fuss")]
    assert sp["united"] == [("Aus dus", "Aus bus")]
    assert (sp["n_old"], sp["n_new"]) == (5, 4) and sc.explained(sp)


def test_block(pair):
    old, new = pair
    text = sc.block(old, new, sc.compare(old, new), "A", "B", "2026-02-03", "2026-07-08")
    assert "### Species added and removed since A\n" in text
    assert "| Released | 3 February 2026 | 8 July 2026 |" in text
    assert "| LPSN and NCBI data accessed | 1 January 2026 | 1 June 2026 |" in text
    assert "| Species | 5 | 4 |" in text and "| Type strains | 5 | 5 |" in text
    assert "- **Species added (1):** *Aus hus*\n" in text
    assert "- **Species removed (2):** *Aus eus*, *Aus dus* (united with *Aus bus*)\n" in text
    assert "- **Species renamed (2):** *Aus cus* is now *Bus cus*, *Aus fus* is now *Aus fuss*\n" in text
    assert "- **Other changes of names and subspecies (1):** *Aus bus* subsp. *ius* is new\n" in text


def test_nothing_changed(tmp_path):
    names = [("1", "Aus bus"), ("2", "Aus cus")]
    old, new = release(tmp_path / "old", names), release(tmp_path / "new", names)
    assert sc.compare(old, new) == []
    assert sc.species_lines(sc.species_level(old, new, [])) == [
        "- **Species added (0):** none", "- **Species removed (0):** none", "- **Species renamed (0):** none"]


def test_stops_where_the_counts_are_not_explained(tmp_path, capsys):
    """Two species that both read as renamed to one: the lists would hide that a species is gone."""
    release(tmp_path / "old", [("1", "Aus bus"), ("2", "Aus cus")])
    release(tmp_path / "new", [("3", "Bus dus")], [("Aus bus", "Bus dus", "homotypic"), ("Aus cus", "Bus dus", "homotypic")])
    with pytest.raises(SystemExit) as stop:
        sc.main([str(tmp_path / "old"), str(tmp_path / "new")])
    assert "is not 1" in str(stop.value)
    assert capsys.readouterr().out == ""


def test_the_releases_of_this_repository():
    """The current release against the one before it, and the documents that print the result."""
    before = list(version.RELEASES)[-2]
    old = sc.load(os.path.join(REPO, version.EARLIER_RELEASE_ROOT[before]))
    new = sc.load(os.path.join(REPO, version.OUTPUT_ROOT))
    changes = sc.compare(old, new)
    sp = sc.species_level(old, new, changes)
    assert sc.explained(sp)
    with open(os.path.join(REPO, version.OUTPUT_ROOT, "type_strains.csv"), newline="", encoding="utf-8") as fh:
        table = {r["lpsn_id"]: r["species"] for r in csv.DictReader(fh)}
    assert new["species"] == table
    with open(os.path.join(REPO, "CHANGELOG.md"), encoding="utf-8") as fh:
        changelog = fh.read()
    with open(os.path.join(REPO, "README.md"), encoding="utf-8") as fh:
        front_page = fh.read()
    written = sc.block(old, new, changes, before, version.VERSION).split("\n")
    for line in written:
        if line and not line.startswith("| Released |"):   # the days of release are given by hand
            assert line + "\n" in changelog, line
    for line in sc.species_lines(sp):
        assert line + "\n" in front_page, line
