"""Tests of the fetch that need no network: the choice among INSDC 16S records, on synthetic GenBank text, the date of a
fetch, an answer that is cut off or short, and a snapshot that is not whole.

Run: bash src/run.sh test
"""
import http.server
import json
import os
import sys
import threading

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import acquire  # noqa: E402
import lib  # noqa: E402
import snapshot  # noqa: E402

TYPE = {"YZ01", "DSM110539"}
NAMES = {"Lactobacillus nasalidis": "code", "Limosilactobacillus fermentum": "other",
         "Lactobacillus nasalidis subsp. x": "species"}


def record(acc, n, strain="YZ01", organism="Lactobacillus nasalidis", flag=None, base="acgt"):
    seq = (base * (n // 4 + 1))[:n]
    lines = "\n".join(f"{i + 1:>9} {seq[i:i + 60]}" for i in range(0, n, 60))
    tm = f'\n                     /type_material="{flag}"' if flag else ""
    return (f"LOCUS       {acc} {n} bp\nVERSION     {acc}\n  ORGANISM  {organism}\n"
            f'     source          1..{n}\n                     /strain="{strain}"{tm}\nORIGIN\n{lines}\n//\n')


def choose(*records):
    best = acquire._choose_insdc_16s("".join(records), TYPE, lambda n: NAMES.get(n, "absent"))
    return best[0] if best else None


FLAG = "type strain of Lactobacillus nasalidis"


def test_full_length_comes_before_a_flagged_partial():
    assert choose(record("P.1", 1200, flag=FLAG), record("F.1", 1500, organism="Lactobacillus sp.")) == "F.1"


def test_a_partial_needs_the_flag_of_this_name():
    assert choose(record("P.1", 1200, flag=FLAG)) == "P.1"
    assert choose(record("P.1", 1200)) is None
    assert choose(record("P.1", 1200, flag="type strain of Limosilactobacillus fermentum")) is None


def test_a_strain_code_shared_with_another_species_is_not_the_type_strain():
    assert choose(record("W.1", 1500, organism="Limosilactobacillus fermentum")) is None
    assert choose(record("W.1", 1500, organism="Lactobacillus nasalidis subsp. x")) == "W.1"


def test_strain_length_and_ambiguity():
    assert choose(record("S.1", 1500, strain="XYZ 999", flag=FLAG)) is None
    assert choose(record("T.1", 1500, strain="type strain: DSM 110539T", flag=FLAG)) == "T.1"
    assert choose(record("S.2", 1500, strain="DSM 1105391", flag=FLAG)) is None
    assert choose(record("L.1", 299, flag=FLAG)) is None
    assert choose(record("A.1", 1200, flag=FLAG, base="acgtacgtacgtacgtacgtacgtacgtacgn")) is None


def test_a_fetch_that_passes_midnight_keeps_one_date(monkeypatch):
    days = iter(["2026-12-16", "2026-12-17"])

    class Clock:
        @staticmethod
        def now(_tz):
            return type("T", (), {"strftime": staticmethod(lambda _f: next(days))})

    monkeypatch.setattr(acquire, "datetime", Clock)
    acquire._today.cache_clear()
    try:
        assert [acquire._today(), acquire._today()] == ["2026-12-16", "2026-12-16"]
    finally:
        acquire._today.cache_clear()


def test_a_full_record_flagged_for_another_species_is_not_the_type_strain():
    assert choose(record("W.1", 1500, flag="type strain of Limosilactobacillus fermentum")) is None
    assert choose(record("F.1", 1500, organism="Lactobacillus sp.", flag=FLAG)) == "F.1"


@pytest.fixture()
def server(monkeypatch):
    """A web server that answers /<status>/<announced length> with 100 bytes."""
    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            _, status, announced = self.path.split("/")
            self.send_response(int(status))
            self.send_header("Content-Length", announced)
            self.end_headers()
            self.wfile.write(b"line\n" * 20)

        def log_message(self, *_a):
            pass

    monkeypatch.setattr(acquire.time, "sleep", lambda _s: None)
    srv = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_port}"
    srv.shutdown()


def test_a_large_file_that_is_cut_off_raises(server):
    assert list(acquire._lines(f"{server}/200/100")) == ["line"] * 20
    with pytest.raises(lib.LactoError, match="100 of 1,000 bytes"):
        list(acquire._lines(f"{server}/200/1000"))


def test_an_error_page_in_place_of_a_list_of_assemblies_raises(monkeypatch):
    row = "\t".join(["GCF_000000001.1", "33958", "33958"])
    pages = {"refseq": ["#assembly_accession\ttaxid\tspecies_taxid", row], "genbank": ["<html>", "<body>busy</body>", "</html>"]}
    monkeypatch.setattr(acquire, "_lines", lambda url: iter(pages["refseq" if "refseq" in url else "genbank"]))
    with pytest.raises(lib.LactoError, match="assembly_summary_genbank"):
        acquire._stream_summaries({"33958"})


def test_only_not_found_means_that_a_file_does_not_exist(server):
    assert acquire._get(f"{server}/200/100", absent_ok=True) == b"line\n" * 20
    assert acquire._get(f"{server}/404/100", absent_ok=True) is None
    for busy_or_cut_off in ("503/100", "200/1000"):
        with pytest.raises(lib.LactoError):
            acquire._get(f"{server}/{busy_or_cut_off}", absent_ok=True)


def test_an_answer_with_too_few_records_raises(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "x")
    monkeypatch.setattr(acquire.time, "sleep", lambda _s: None)
    answers = iter([b"Error: busy\n", b">A.1 x\nACGT\n>B.1 y\nACGT\n"])
    monkeypatch.setattr(acquire, "_get", lambda *_a, **_k: next(answers))
    assert acquire._efetch(["1", "2"], "fasta").count(">") == 2        # the second try is whole
    monkeypatch.setattr(acquire, "_get", lambda *_a, **_k: b">A.1 x\nACGT\n")
    with pytest.raises(lib.LactoError, match="1 of 2 records"):
        acquire._efetch(["1", "2"], "fasta")


@pytest.fixture()
def frozen(tmp_path, monkeypatch):
    """A small whole snapshot of 2026-12-01."""
    monkeypatch.setattr(snapshot, "FROZEN_ROOT", str(tmp_path))
    monkeypatch.setattr(snapshot, "CURRENT", str(tmp_path / "CURRENT.json"))
    for name in snapshot._LAYOUT:
        p = snapshot.rel_path(name, "2026-12-01")
        os.makedirs(os.path.dirname(p))
        with open(p, "w") as fh:
            fh.write(f"the data of {name}\n")
        acquire._write_manifest(name, "2026-12-01", [p], {})
    return lambda name: snapshot.rel_path(name, "2026-12-01")


def test_a_whole_snapshot_is_taken(frozen):
    snapshot.checkout("2026-12-01")
    assert set(json.load(open(snapshot.CURRENT))["sources"]) == set(snapshot._LAYOUT)


def test_a_snapshot_with_a_file_that_was_cut_off_is_refused(frozen):
    with open(frozen("assembly"), "w") as fh:
        fh.write("the da")
    with pytest.raises(lib.LactoError, match="assembly_raw.json"):
        snapshot.checkout("2026-12-01")
    assert not os.path.exists(snapshot.CURRENT)


def test_a_snapshot_whose_fetch_broke_off_is_refused(frozen):
    os.remove(frozen("insdc_16s"))
    with pytest.raises(lib.LactoError, match="insdc_16s"):
        snapshot.checkout("2026-12-01")
