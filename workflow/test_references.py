"""The references of the amplicon workflow: a run reads the reference it is given and no older index, the 16S copies of the
type genomes are taken from every genome or not at all, and the screen of further genomes' 16S copies marks an assembly
error and no scattered differences. Run by bash src/run.sh test."""
from __future__ import annotations

import os
import random
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_conspecifics as bc  # noqa: E402
import classify  # noqa: E402

random.seed(1)
GENE = "".join(random.choice("ACGT") for _ in range(1500))
OTHER = "".join(random.choice("ACGT") for _ in range(1500))

# What unassign does with its reference: it searches the index beside it where there is one.
UNASSIGN = """#!/usr/bin/env python3
import os, subprocess, sys
a = sys.argv
ref, out = a[a.index("--type_strain_fasta") + 1], a[a.index("--output_dir") + 1]
udb = os.path.splitext(ref)[0] + ".udb"
names = dict(x[1:].rstrip().split("\\t") for x in open(ref) if x.startswith(">"))
hits = subprocess.run(["vsearch", "--usearch_global", a[1], "--db", udb if os.path.exists(udb) else ref, "--id", "0.9",
                       "--userout", "/dev/stdout", "--userfields", "query+target", "--quiet"],
                      capture_output=True, text=True, check=True).stdout.split()
with open(os.path.join(out, "unassigner_output.tsv"), "w") as fh:
    fh.write("query_id\\tspecies\\tprobability_incompatible\\n")
    fh.write(f"q\\t{names.get(hits[1], 'of the old index')}\\t0\\n" if hits else "q\\tNA\\tNA\\n")
"""


@pytest.mark.parametrize("jobs", [1, 4])
def test_a_run_does_not_read_an_index_of_an_older_reference(tmp_path, monkeypatch, jobs):
    exe = tmp_path / "bin" / "unassign"
    exe.parent.mkdir()
    exe.write_text(UNASSIGN)
    exe.chmod(0o755)
    monkeypatch.setenv("PATH", f"{exe.parent}:{os.environ['PATH']}")
    ref, q = tmp_path / "ref.fasta", tmp_path / "q.fasta"
    q.write_text(f">q\n{GENE}\n")
    ref.write_text(f">old\tAus bus\n{GENE}\n")
    subprocess.run(["vsearch", "--makeudb_usearch", str(ref), "--output", str(tmp_path / "ref.udb"), "--quiet"], check=True)
    ref.write_text(f">new\tAus cus\n{OTHER}\n")                      # an update, with the old index left beside it
    assert classify.classify(str(q), str(tmp_path / "out"), str(ref), jobs=jobs)[0].call == "not_assigned"
    ref.write_text(f">new\tAus cus\n{GENE}\n")
    assert classify.classify(str(q), str(tmp_path / "out"), str(ref), jobs=jobs)[0].compatible == [("Aus cus", 0.0)]


def test_a_missing_genome_stops_the_set_of_16s_copies(tmp_path):
    import hashlib
    (tmp_path / "genomes").mkdir()
    (tmp_path / "ops.csv").write_text("accession,name,locus,extraction_method,contig,start,end,strand,length,is_partial,sha256\n" + "".join(
        f"{a},Aus bus,c1#1,pgap,c1,1,1500,+,1500,false,{hashlib.sha256(GENE.encode()).hexdigest()}\n" for a in ("GCF_1.1", "GCF_2.1")))
    (tmp_path / "aside.csv").write_text("accession\n")                  # nothing set aside is no fault
    run = [sys.executable, os.path.join(HERE, "pipeline", "build_multicopy_reference.py"), "--operons", str(tmp_path / "ops.csv"),
           "--genomes", str(tmp_path / "genomes"), "--quarantine", str(tmp_path / "aside.csv"), "--out", str(tmp_path / "out.fasta")]
    (tmp_path / "genomes" / "GCF_1.1.fna").write_text(f">c1\n{GENE}\n")
    p = subprocess.run(run, capture_output=True, text=True)
    assert p.returncode != 0 and "GCF_2.1" in p.stderr and not (tmp_path / "out.fasta").exists()
    (tmp_path / "genomes" / "GCF_2.1.fna").write_text(f">c1\n{GENE}\n")
    assert subprocess.run(run, capture_output=True).returncode == 0 and (tmp_path / "out.fasta").read_text().count(">") == 2


def differences(copy):
    return bc.dense_stretch((copy, GENE))[2]


def test_the_screen_marks_a_stretch_and_not_scattered_differences():
    scattered = list(GENE)
    for i in range(20, 1500, 40):                                    # 37 differences, 2.5 in 100
        scattered[i] = "A" if scattered[i] != "A" else "C"
    assert differences("".join(scattered)) < bc.MIN_DIFFERENCES
    assert differences(GENE[30:-30]) == 0                             # a ragged end is no difference
    assert differences(GENE[:600] + "N" * 74 + GENE[674:]) == 0        # nor is an ambiguous base
    assert differences(GENE[:600] + GENE[674:]) == 74                 # a lost stretch
    assert differences(GENE[:600] + GENE[526:]) == 74                 # a repeated one
    assert differences(GENE[:600] + OTHER[600:700] + GENE[700:]) >= 50  # the gene of another organism
