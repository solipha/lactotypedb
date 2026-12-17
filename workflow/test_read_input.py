"""What classify_amplicons.sh does with the user's files before step 1: they are cleaned, or the run stops with a message that says what is
wrong. Run by bash src/run.sh test."""
from __future__ import annotations

import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paths  # noqa: E402

REGIONS = os.path.join(paths.DB_OUTPUT_ROOT, "regions", "reference")


def inserts(region, n):
    out = []
    for line in open(os.path.join(REGIONS, f"{region}.fasta")):
        if not line.startswith(">"):
            out.append(line.strip())
    return out[::len(out) // n][:n]


def run(tmp_path, text, region="V3-V4", seqtab=None):
    """(exit code, message, the cleaned sequences or None)"""
    src, out = tmp_path / "in.fasta", tmp_path / "run"
    src.write_bytes(text if isinstance(text, bytes) else text.encode())
    args = ["--input", str(src), "--region", region, "--regions", REGIONS, "--out", str(out)]
    if seqtab is not None:
        (tmp_path / "tab.tsv").write_bytes(seqtab)
        args += ["--seqtab", str(tmp_path / "tab.tsv")]
    p = subprocess.run([sys.executable, os.path.join(HERE, "pipeline", "read_input.py"), *args], capture_output=True, text=True)
    fa = out / "queries.fasta"
    return p.returncode, p.stdout + p.stderr, fa.read_text() if fa.exists() else None


def fasta(seqs, name="sq{};size=10;"):
    return "".join(f">{name.format(i)}\n{s}\n" for i, s in enumerate(seqs, 1))


def test_names_of_dada2_windows_files_and_small_letters_are_read(tmp_path):
    a, b = inserts("V3-V4", 2)
    text = b"\xef\xbb\xbf" + f">sq1;size=10;\r\n{a.lower()}\r\n>sq2 a note\r\n{b[:60]}\r\n{b[60:]}\r\n".encode()
    rc, _msg, got = run(tmp_path, text, seqtab=b"\xef\xbb\xbfsample\tsequence\tcount\r\ns1\t" + a.encode() + b"\t5\r\n")
    assert (rc, got) == (0, f">sq1\n{a}\n>sq2\n{b}\n")
    assert (tmp_path / "run" / "feat_region.tsv").read_text() == "feat_id\tregion\nsq1\tV3-V4\nsq2\tV3-V4\n"
    assert (tmp_path / "run" / "seqtab.tsv").read_bytes() == b"sample\tsequence\tcount\ns1\t" + a.encode() + b"\t5\n"


@pytest.mark.parametrize("text, says", [
    ("", "holds no sequence"),
    ("ACGT\n", "is no FASTA file"),
    (">q1\nACGT\n>q2\n>q3\nACGT\n", "without a sequence: 1 (q2)"),
    (">q1\nACGT\n>q1;size=3\nACGA\n", "names that occur twice: 1 (q1)"),
    (">q1\nACGTACGT\n>q2 x\nACGNNACGT\n", "other letters than A, C, G and T: 1 (q2)"),
])
def test_a_file_that_cannot_be_read_stops_the_run(tmp_path, text, says):
    rc, msg, got = run(tmp_path, text)
    assert rc == 1 and says in msg and got is None


def test_sequences_that_still_carry_the_primers_stop_the_run(tmp_path):
    with_primers = ["CCTACGGGAGGCAGCAG" + s + "GGATTAGATACCCTGGTAGTC" for s in inserts("V3-V4", 6)]
    rc, msg, got = run(tmp_path, fasta(with_primers))
    assert rc == 1 and "still carry a primer of V3-V4" in msg and got is None


@pytest.mark.parametrize("of, given, ok", [("V3-V4", "V3-V4", True), ("V6", "V6", True), ("V1-V2", "V1-V2", True),
                                           ("V4", "V3-V4", True),      # reads of one end alone lie within the region
                                           ("V3-V4", "V4", False), ("V1-V2", "V3-V4", False), ("V5-V6", "V4", False),
                                           ("V6", "V4", False), ("V6", "V3-V4", False), ("V3", "V1-V2", False)])     # short sequences
def test_a_wrong_region_stops_the_run(tmp_path, of, given, ok):
    rc, msg, _got = run(tmp_path, fasta(inserts(of, 6)), region=given)
    assert (rc == 0) == ok, msg
    assert ok or f"do not lie in {given}" in msg


def test_sequences_of_other_families_and_the_other_strand_are_taken(tmp_path):
    ecoli = [line for line in open(os.path.join(HERE, "example", "queries.fasta"))]
    i = next(n for n, line in enumerate(ecoli) if "coli" in line)
    s = ecoli[i + 1].strip()
    assert run(tmp_path, f">e\n{s}\n")[0] == 0
    assert run(tmp_path, f">e\n{s[::-1].translate(str.maketrans('ACGT', 'TGCA'))}\n")[0] == 0
