"""Step 3 on sequences with a known answer: which matches withdraw a variant, and which do not. Runs pipeline/stage3_novelty.sh
itself, with the vsearch of the environment. Run by bash src/run.sh test."""
from __future__ import annotations

import csv
import os
import random
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = {"A": "R", "G": "R", "C": "Y", "T": "Y"}
NEXT = {"A": "C", "C": "G", "G": "T", "T": "A"}


def changed(seq, every, start=0):
    """seq with another base at every `every`-th position."""
    return "".join(NEXT[b] if i % every == start else b for i, b in enumerate(seq))


def step3(tmp_path, variants, typestrains, copies, conspecifics, inserts=()):
    """name -> (fate, detail) of variants that fit no species at step 2. Each of the others is a list of (name, sequence)."""
    env = tmp_path / "conda" / "envs" / "standin" / "bin"
    env.mkdir(parents=True)
    for tool, path in (("python", sys.executable), ("vsearch", shutil.which("vsearch"))):
        (env / tool).symlink_to(path)

    def fasta(name, records):
        p = tmp_path / name
        p.write_text("".join(f">{h}\n{s}\n" for h, s in records))
        return str(p)
    (tmp_path / "s2.tsv").write_text("query_id\tcall\n" + "".join(f"{n}\tnot_assigned\n" for n, _ in variants))
    (tmp_path / "region.tsv").write_text("feat_id\tregion\n" + "".join(f"{n}\tV3-V4\n" for n, _ in variants))
    (tmp_path / "fallback").mkdir()
    fasta("fallback/V3-V4.fasta", inserts)
    run = ["bash", os.path.join(HERE, "pipeline", "stage3_novelty.sh"), "--stage2", str(tmp_path / "s2.tsv"), "--fasta", fasta("q.fasta", variants),
           "--outdir", str(tmp_path / "out"), "--typestrains", fasta("ts.fasta", typestrains), "--multicopy", fasta("copies.fasta", copies),
           "--conspecific", fasta("further.fasta", conspecifics), "--env", "standin", "--threads", "2",
           *(["--fallback", str(tmp_path / "fallback"), "--featregion", str(tmp_path / "region.tsv")] if inserts else [])]
    p = subprocess.run(run, capture_output=True, text=True, env={**os.environ, "MAMBA_ROOT_PREFIX": str(tmp_path / "conda"), "HOME": str(tmp_path)})
    assert p.returncode == 0, p.stdout + p.stderr
    with open(tmp_path / "out" / "stage3_fate.tsv", newline="") as fh:
        return {r["feature"]: (r["fate"].removeprefix("removed_").removesuffix("_clustered"), r["detail"]) for r in csv.DictReader(fh, delimiter="\t")}


def test_a_match_withdraws_a_variant_over_its_whole_length_alone(tmp_path):
    random.seed(11)
    gene = {n: "".join(random.choice("ACGT") for _ in range(1500)) for n in ("cut", "edge", "codes", "copy", "genome", "insert")}
    variant = {n: g[400:820] for n, g in gene.items()}                      # 420 nt, as V3-V4
    coded = lambda g, a, n: g[:a] + "".join(CODE[b] for b in g[a:a + n]) + g[a + n:]           # noqa: E731
    got = step3(
        tmp_path, list(variant.items()), [(f"T_{n}", changed(g, 18)) for n, g in gene.items()],
        # a copy that begins 186 bases inside the variant, one that begins 5 inside, and a whole one with 4 differences
        [("c1|A x", gene["cut"][586:]), ("c2|A x", gene["edge"][405:]), ("c3|A x", changed(gene["copy"], 105))],
        # a copy that leaves 24 bases of the variant open, and a whole one
        [("g1 x", coded(gene["codes"], 450, 24)), ("g2 x", changed(gene["genome"], 105))],
        # inserts of a type strain without a sequence, the first with 24 open bases
        [("Aus_bus|x", coded(gene["insert"], 450, 24)[400:820]), ("Aus_cus|x", variant["insert"][:400] + changed(variant["insert"][400:], 3))])
    assert {n: fate for n, (fate, _) in got.items()} == {
        "cut": "candidate", "edge": "multicopy_rrn", "codes": "candidate", "copy": "multicopy_rrn", "genome": "conspecific",
        "insert": "unrepresented_species"}
    assert got["edge"][1] == "c2|A@98.8"                                    # 415 of 420: the 5 bases beyond the copy are differences
    assert got["insert"][1].startswith("Aus_cus|x@")                        # 7 differences, and not the insert with the open bases
