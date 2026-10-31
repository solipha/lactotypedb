"""Tests of stage.py's download path: a genome download is kept only after NCBI's md5 and a full
decompression pass, and a download that fails either check leaves no file where a later run would
borrow it.

NCBI is replaced by an in-memory assembly directory, so the tests use no network.

Run: bash src/run.sh test
"""
import gzip
import hashlib
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib  # noqa: E402
import stage  # noqa: E402

ACC = "GCF_000014425.1"
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/014/425/GCF_000014425.1_ASM1442v1"
REMOTE = "GCF_000014425.1_ASM1442v1_genomic.fna.gz"
GENOME = gzip.compress(b">NC_008526.1 Lactobacillus casei\n" + b"ACGT" * 5000 + b"\n", mtime=0)


@pytest.fixture
def ncbi(monkeypatch, tmp_path):
    """filename -> bytes served for the assembly directory; a missing name answers HTTP 404."""
    files = {}

    def get(url, tries=3):
        name = url.rsplit("/", 1)[-1]
        if name not in files:
            raise lib.LactoError(f"{url}: HTTP 404")
        return files[name]

    monkeypatch.setattr(stage, "_get", get)
    monkeypatch.setattr(stage, "DST_GENOMES", str(tmp_path / "genomes"))
    return files


def _md5(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def _stage():
    return stage._borrow_or_download(ACC, "", FTP, "genome", {}, ".fna.gz", "_genomic.fna.gz")


def _left_on_disk() -> list[str]:
    d = stage.DST_GENOMES
    return sorted(os.listdir(d)) if os.path.isdir(d) else []


def test_a_verified_download_is_kept(ncbi):
    ncbi[REMOTE] = GENOME
    ncbi["md5checksums.txt"] = f"{_md5(GENOME)}  ./{REMOTE}\n".encode()
    row = _stage()
    assert row["origin"] == "downloaded" and row["sha256"] == hashlib.sha256(GENOME).hexdigest()
    assert _left_on_disk() == [f"{ACC}.fna.gz"]


@pytest.mark.parametrize("case", ["checksum_fetch_fails", "file_not_listed", "md5_mismatch", "truncated"])
def test_a_failed_download_leaves_nothing(ncbi, case):
    body = GENOME[: len(GENOME) // 2] if case == "truncated" else GENOME
    ncbi[REMOTE] = body
    if case == "file_not_listed":
        ncbi["md5checksums.txt"] = f"{_md5(body)}  ./another_file.fna.gz\n".encode()
    elif case == "md5_mismatch":
        ncbi["md5checksums.txt"] = f"{'0' * 32}  ./{REMOTE}\n".encode()
    elif case == "truncated":
        ncbi["md5checksums.txt"] = f"{_md5(body)}  ./{REMOTE}\n".encode()
    with pytest.raises(lib.LactoError):
        _stage()
    assert _left_on_disk() == []
