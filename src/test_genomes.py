"""The tables of src/genomes.py on small inputs, and the rule of emit.py on a copy that lacks a stretch of the gene.
Run by bash src/run.sh test."""
from __future__ import annotations

import os

import ani
import checks
import genomes
import lib
import pytest


class Index:
    """The one lookup genome_rows makes, for a type assembly the build does not list."""
    recs = {1: {"lpsn_address": "https://lpsn.dsmz.de/species/aus-bus"}, 2: {"lpsn_address": ""}}

    def lookup_name(self, name):
        return (frozenset(), {"Aus bus": 1, "Aus cus": 2}.get(name), "exact")


SPECIES = {"1": "Aus bus", "2": "Aus cus"}


def report(query, best, ani, name="Aus bus", own=""):
    return {"genbank-accession": query, "best-match-type-assembly": best, "best-match-species-name": name,
            "best-match-type-ANI": ani, "best-match-type-qcoverage": "90", "best-match-type-scoverage": "88",
            "declared-type-ANI": own or "na", "declared-type-qcoverage": "na", "best-match-status": "species-match",
            "taxonomy-check-status": "OK", "assembly-type-category": "suspected-type" if query == best else "na"}


def rows():
    asm = [{"accession": f"GCF_00000000{i}.1", "genbank_accession": f"GCA_00000000{i}.1", "organism_raw": "x",
            "assembly_status": "Contig"} for i in range(1, 7)]
    led = [{"accession": a["accession"], "label": x, "lpsn_id": i}
           for a, (x, i) in zip(asm, [("type", "1"), ("non_type", "1"), ("non_type", "2"), ("unassigned", ""), ("non_type", "1"), ("non_type", "2")])]
    rep = {"000000002": report("GCA_000000002.1", "GCA_000000001.1", "99.1", own="99.1"),
           "000000003": report("GCA_000000003.1", "GCA_000000001.1", "96.0", own="80.0"),
           "000000004": report("GCA_000000004.1", "GCA_000000099.1", "97.0", name="Aus cus"),
           "000000006": report("GCA_000000006.1", "GCA_000000005.1", "97.5", name="Aus cus")}
    tg = [{"accession": "GCF_000000001.1", "lpsn_id": "1"}]
    return genomes.genome_rows(asm, led, tg, SPECIES, rep, Index())


def test_rows_join_refseq_and_genbank_and_keep_every_assembly():
    r = {x["accession"][-3]: x for x in rows()}
    assert [r[k]["ani"] for k in "12345"] == ["", "99.1", "96.0", "97.0", ""]
    assert (r["3"]["species"], r["3"]["closest_species"]) == ("Aus cus", "Aus bus")   # no name is changed
    assert (r["2"]["ncbi_match_status"], r["5"]["ncbi_match_status"], r["5"]["ncbi_type_category"]) == ("species-match", "", "")
    assert r["2"]["closest_type_genome"] == "GCF_000000001.1"      # the report names the GenBank copy
    # a type assembly that is no type genome of the database, such as one of a synonym: by its name, and by the
    # accession it has in this table, where the table holds it
    assert (r["4"]["closest_species"], r["4"]["closest_type_genome"]) == ("Aus cus", "GCA_000000099.1")
    assert (r["6"]["closest_species"], r["6"]["closest_type_genome"]) == ("Aus cus", "GCF_000000005.1")


def pair(a, b, ani, cov_a="90.00", cov_b="80.00"):
    return {"lpsn_id_a": a, "name_a": SPECIES[a], "lpsn_id_b": b, "name_b": SPECIES[b], "ani_min": ani,
            "coverage_a": cov_a, "coverage_b": cov_b}


def test_closest_type_strain_reads_each_side_of_a_pair():
    near = genomes.closest_type_strain([pair("1", "2", "94.100")])
    assert near == {"1": ("Aus cus", "94.100", "90.00", "80.00"), "2": ("Aus bus", "94.100", "80.00", "90.00")}
    assert genomes.closest_type_strain([pair("1", "2", "")]) == {}


def test_the_closest_type_strain_has_the_highest_ani_and_that_is_the_lower_direction():
    far, near = pair("1", "2", "81.000"), dict(pair("1", "2", "94.100"), lpsn_id_b="3", name_b="Aus dus")
    for order in ([far, near], [near, far]):
        assert genomes.closest_type_strain(order)["1"][:2] == ("Aus dus", "94.100")
    hit = {("a", "b"): (95.0, 80.0), ("b", "a"): (94.0, 70.0), ("a", "c"): (90.0, 60.0)}
    assert ani.both_ways(hit, "a", "b") == {"ani_a_to_b": "95.000", "ani_b_to_a": "94.000", "ani_min": "94.000",
                                            "coverage_a": "80.00", "coverage_b": "70.00"}
    assert ani.both_ways(hit, "a", "c")["ani_min"] == ""


def test_type_strain_rows():
    t = {"representatives": [{"lpsn_id": "1", "source": "genome", "source_accession": "GCF_000000001.1", "locus": "c#1", "length": "1570"}],
         "database_ledger": [{"lpsn_id": "1", "reason": ""}, {"lpsn_id": "2", "reason": "none"}],
         "representative_genome": [{"lpsn_id": "1", "accession": "GCF_000000001.1"}],
         "type_genomes": [{"lpsn_id": "1", "accession": "GCF_000000001.1", "passes_mimag": "true"}],
         "synonyms": [{"correct_lpsn_id": "1", "syn_name": "Bus bus", "syn_status_kind": "synonym"},
                      {"correct_lpsn_id": "1", "syn_name": "Aus bus", "syn_status_kind": "synonym"},
                      {"correct_lpsn_id": "1", "syn_name": "Aus parent", "syn_status_kind": "correct name"}],
         "qc_contaminated_genomes": [],
         "genome_ledger": [],
         "ani_between_type_strains": [pair("1", "2", "94.100")],
         "fallback_regions": [{"lpsn_id": "2", "region": "V4", "admitted": "true"}, {"lpsn_id": "2", "region": "V3", "admitted": "false"}]}
    codes = [{"lpsn_id": i, "name": n, "rank": "species", "type_strain_names": "DSM 1"} for i, n in SPECIES.items()]
    a, b = genomes.type_strain_rows(codes, t, SPECIES, rows(), {"1": "99.87"}, Index())
    assert (a["n_other_genomes"], a["n_other_genomes_ncbi_ok"], a["has_16s"], a["synonyms"]) == ("2", "1", "yes", "Bus bus")
    assert (a["identity_to_lpsn_16s"], b["identity_to_lpsn_16s"]) == ("99.87", "")
    assert (b["n_other_genomes"], b["has_16s"], b["missing_16s_reason"], b["regions_recovered"]) == ("2", "no", "none", "V4")


def test_a_value_on_the_wrong_assembly_is_caught():
    with pytest.raises(lib.CheckFailed):
        checks.genomes_table_carries_the_report(({"1": ("98", "90", "OK")}, {"1": ("89", "90", "OK")}))


@pytest.mark.parametrize("rows, quarantined, want", [
    ([], set(), "NCBI holds no genome"),
    ([{"accession": "GCF_000829055.1", "passes_mimag": "false", "name": "x", "checkm_completeness": "86.97",
       "checkm_contamination": "0.37"}], set(),
     "no genome has at least 90% completeness and at most 5% contamination (CheckM): GCF_000829055.1 (86.97%, 0.37%)"),
    ([{"accession": "A", "passes_mimag": "true", "name": "x"}], {"A"}, "set aside for a 16S copy"),
])
def test_why_a_type_strain_has_no_type_genome(rows, quarantined, want):
    assert genomes.missing_genome_reason(rows, quarantined).startswith(want)


def test_the_reason_names_the_type_strain_a_misfiled_genome_is_of():
    g = {"accession": "GCF_1.1", "ani": "99.99", "closest_type_genome": "GCF_2.1", "closest_species": "Aus cus"}
    assert genomes.missing_genome_reason([], set(), [g]) == ("the genome NCBI flags as its type material, GCF_1.1, is one of another type "
                                                              "strain: 99.99% ANI to GCF_2.1, Aus cus")


def test_barrnap_does_not_say_whether_a_gene_is_cut_off(tmp_path, monkeypatch):
    import operons
    contig = "ACGT" * 400
    (tmp_path / "g.fna").write_text(f">c1\n{contig}\n")
    monkeypatch.setattr(lib, "run_cmd", lambda *a, **k: "##gff-version 3\nc1\tbarrnap:1.10.5\trRNA\t1\t1500\t0\t+\t.\tName=16S_rRNA;product=16S ribosomal RNA\n")
    copy, = operons.barrnap_copies(str(tmp_path / "g.fna"), str(tmp_path))
    assert operons.partial_flag(copy) == "" and operons.eligible({**copy, "n_ambiguous": 0, "length": 1500})
    assert [operons.partial_flag({"is_partial": x}) for x in (True, False)] == ["true", "false"]


def test_an_admitted_genome_without_a_reason_stops():
    with pytest.raises(lib.LactoError):
        genomes.missing_genome_reason([{"accession": "A", "passes_mimag": "true", "name": "x"}], set())


def test_every_column_of_the_main_tables_is_described():
    import schemas
    for sch in (schemas.TYPE_STRAINS, schemas.GENOMES, schemas.SPECIES_BY_REGION, schemas.ANI_BETWEEN_TYPE_STRAINS):
        assert set(schemas.COLUMN_TEXT[sch.name]) == set(sch.columns)


def test_the_closest_species_in_a_region():
    seqs = {"Aus bus": {"ACGTACGTAC", "ACGTTCGTAC"}, "Aus cus": {"ACGTACGTAC"}, "Aus dus": {"ACGTACGTNC"},
            "Aus eus": {"ACGTACGACC"}}
    r = {x["species"]: (x["differences"], x["closest_species"]) for x in genomes.region_rows("V4", seqs, [*seqs, "Aus fus"])}
    assert r["Aus bus"] == ("0", "Aus cus;Aus dus")               # the closer of its two, and N is no difference
    assert r["Aus eus"] == ("1", "Aus dus")                       # T and A against A and C, where N hides one
    assert r["Aus fus"] == ("", "")                               # no sequence covers the region


def test_a_copy_that_lost_a_stretch_does_not_represent_the_type_strain():
    import random

    import emit
    random.seed(3)
    gene = "".join(random.choice("ACGT") for _ in range(1500))
    assert emit.lost_stretch(gene[:107] + gene[181:], gene) == 74
    assert emit.lost_stretch(gene[40:-40], gene) == 0             # ragged ends
    assert emit.lost_stretch(gene[:700] + "ACGTACGTACGTACGTACGTACGT" + gene[700:], gene) == 0    # the record lacks it
    row = {"lpsn_id": "1", "source": "genome", "n_ambiguous": 0, "length": 1502, "lost_stretch": 0}
    checks.representatives_obey_copy_policy([row])
    with pytest.raises(lib.CheckFailed):
        checks.representatives_obey_copy_policy([{**row, "lost_stretch": 74}])


def test_annotations_of_another_snapshot_do_not_stay(tmp_path, monkeypatch):
    import tarfile

    import snapshot
    tar = tmp_path / "pgap.tar"
    new = tmp_path / "GCF_1.1.rna.fna.gz"
    new.write_bytes(b"new")
    with tarfile.open(tar, "w") as tf:
        tf.add(new, arcname=f"./{new.name}")           # the form the frozen archives hold
    dest = tmp_path / "pgap"
    dest.mkdir()
    removed = []
    real = os.remove
    monkeypatch.setattr(snapshot.os, "remove", lambda p: (removed.append(os.path.basename(p)), real(p)))
    (dest / "GCF_1.1.rna.fna.gz").write_bytes(b"old")
    (dest / "GCF_2.1.rna.fna.gz").write_bytes(b"of another snapshot")
    monkeypatch.setattr(snapshot, "optional", lambda name: snapshot.Source("pgap", "d", str(tar), "x"))
    assert snapshot.materialize_pgap(str(dest)) == 1
    assert sorted(p.name for p in dest.iterdir()) == ["GCF_1.1.rna.fna.gz"] and removed == ["GCF_2.1.rna.fna.gz"]
    assert (dest / "GCF_1.1.rna.fna.gz").read_bytes() == b"new"


def test_the_manifest_takes_the_tables_of_this_build_alone(tmp_path):
    import finalize
    for t in finalize.TABLES:
        (tmp_path / f"{t}.csv").write_text("x\n")
    assert len(finalize.tables(str(tmp_path))) == len(finalize.TABLES)
    (tmp_path / "of_an_earlier_version.csv").write_text("x\n")
    with pytest.raises(lib.CheckFailed):
        finalize.tables(str(tmp_path))
    (tmp_path / "of_an_earlier_version.csv").unlink()
    (tmp_path / "codes.csv").unlink()
    with pytest.raises(lib.CheckFailed):
        finalize.tables(str(tmp_path))


def test_a_renamed_type_strain_is_one_row_of_the_changelog():
    import emit
    rec = lambda src, seq: {"source": src, "seq": seq}                   # noqa: E731
    old = {"Aus bus": rec("G1", "ACGT"), "Cus dus": rec("R1", "ACGT"), "Eus eus": rec("G3", "ACGT"), "Fus fus": rec("G4", "AAAA")}
    new = {"Aus bus": rec("G1", "ACGT"), "Aus dus": rec("G2", "ACGTT"), "Aus fus": rec("G4", "AAAA"), "Aus novus": rec("G5", "CCCC")}
    names = {"Aus bus", "Aus dus", "Aus fus", "Aus novus", "Aus tacitus"}
    rows = emit.changelog_rows(old, new, names, {"Cus dus": "Aus dus", "Fus fus": "Aus fus", "Eus eus": "Gus eus"}, False)
    got = {r["name"]: (r["status"], r["note"]) for r in rows}
    assert got == {"Aus bus": ("unchanged", ""), "Aus novus": ("added", "no sequence in the release before"),
                   "Aus dus": ("renamed", "was Cus dus; edit_distance=1; source R1 -> G2"), "Aus fus": ("renamed", "was Fus fus"),
                   "Aus tacitus": ("abstained", "no usable 16S in any tier"), "Eus eus": ("removed", "not in this release (was G3)")}
    # a name that stays a name of the release is not renamed, whatever other name leads to it
    assert [r["status"] for r in emit.changelog_rows(old, {"Aus bus": rec("G1", "ACGT")}, {"Aus bus"}, {"Cus dus": "Aus bus"}, False)
            if r["name"] == "Cus dus"] == ["removed"]


def test_the_note_of_a_name_that_became_a_synonym():
    import emit
    rec = {"source": "G1", "seq": "ACGT"}
    rows = emit.changelog_rows({"Aus bus": rec, "Aus cus": rec}, {"Aus bus": rec}, {"Aus bus"}, {"Aus cus": "Aus bus"}, False)
    assert {r["name"]: (r["status"], r["note"]) for r in rows} == {
        "Aus bus": ("unchanged", ""), "Aus cus": ("removed", "now a synonym of Aus bus (was G1)")}


@pytest.mark.parametrize("a, b, want", [
    ("ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGT", 100),
    ("ACGTACGTACGTACGTACGTACGT", "ACGTACGTACATACGTACGTACGT", 100 * 23 / 24),        # a mismatch
    ("ACGTACGTACGTACGTACGTACGT", "TTTTTACGTACGTACGTACGTACGTACGTGGGGG", 100),        # ends that overhang
    ("ACGTACGTACGT", "ACGTAGTACGT", 100 * 11 / 12),                                  # a gap
    ("ACGTACGTACGTACGTACGTACGT", "ACGTACNNACGTRCGTACGTACGT", 100),                  # bases the record leaves open
])
def test_identity(a, b, want):
    assert genomes.identity(a, b) == pytest.approx(want)


def test_a_subspecies_belongs_to_the_species_under_its_current_genus():
    codes = [{"lpsn_id": "1", "name": "Lactobacillus casei subsp. pseudoplantarum"}, {"lpsn_id": "2", "name": "Aus bus"}]
    syn = [{"syn_name": "Lactobacillus casei", "correct_name": "Lacticaseibacillus casei", "relation": "homotypic"},
           {"syn_name": "Aus bus", "correct_name": "Aus cus", "relation": "heterotypic"}]
    assert genomes.species_of(codes, syn) == {"1": "Lacticaseibacillus casei", "2": "Aus bus"}


def test_a_locus_with_an_assembly_gap_is_no_foreign_gene():
    import emit
    own, gap, foreign = "ACGT" * 350, "ACGT" * 300 + "N" * 95 + "TTGG" * 30, "GGCC" * 60
    score = {lib.sha256_seq(own): 99.0, lib.sha256_seq(gap): 70.0, lib.sha256_seq(foreign): 77.0}
    seqs = {("GCF_1.1", "a#1", "pgap"): own, ("GCF_1.1", "b#1", "barrnap"): gap,
            ("GCF_2.1", "a#1", "pgap"): own, ("GCF_2.1", "c#1", "pgap"): foreign}
    foreign_copies, broken = emit.foreign_genes(seqs, score)
    assert foreign_copies == {"GCF_2.1": (77.0, "c#1", "pgap")} and broken == {"GCF_1.1:b#1": 70.0}


def test_blast_and_vsearch_read_the_whole_name():
    import version
    heads = [h for h, _s in lib.read_fasta(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                                         version.OUTPUT_ROOT, "lactotypedb.fasta"))]
    assert len({h.split()[0] for h in heads}) == len(heads)             # they read a header up to its first space
    assert "Lactobacillus delbrueckii subsp. bulgaricus" in {lib.fasta_name(h) for h in heads}
