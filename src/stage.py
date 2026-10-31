#!/usr/bin/env python3
"""Ensure every type genome's assembly FASTA and PGAP rna_from_genomic are on local disk.

Staging works two ways: **borrow** each type genome from the most recent local download
(data/genomes, data/pgap), and **download** any the cohort added, from the `ftp_path` NCBI
records for that assembly. Everything stays inside the repo's data/ tree.

Copy, never symlink; a symlink tree is a read-only shim. A downloaded file is verified against NCBI's published md5,
a borrowed file against its own bytes. operons.py reads `data/genomes/<acc>.fna[.gz]` and
`data/pgap/<acc>.rna.fna.gz`, keyed by the type-genome accession, so a file found only under
the assembly's paired accession is copied to the accession operons will look for (normalise
both sides of the membership test into one key space).
"""

from __future__ import annotations

import collections
import gzip
import json
import os
import shutil
import sys
import urllib.request
import zlib

import pandas as pd

import lib
import snapshot
import version

DST_GENOMES = "data/genomes"
DST_PGAP = "data/pgap"
TABLES = snapshot.TABLES

# `origin` (borrowed vs downloaded) is process state: it flips between a fresh-download run
# and a re-run that borrows what the first run left on disk. It is reported in the run log,
# never written to the deposited table, so staging.csv stays byte-identical on re-run.
STAGING = lib.schema(
    "staging",
    columns=["accession", "kind", "path", "sha256", "size_bytes"],
    key=["accession", "kind"],
)


def _get(url: str, tries: int = 3) -> bytes:
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": f"lactotypedb/{version.VERSION}"})
            with urllib.request.urlopen(req, timeout=300) as r:
                if r.status != 200:
                    raise lib.LactoError(f"{url.split('?')[0]}: HTTP {r.status}")
                return r.read()
        except Exception as e:  # noqa: BLE001
            if attempt == tries - 1:
                raise lib.LactoError(f"{url}: {e}") from e
    raise AssertionError("unreachable")


def _existing_keymap(directory: str, suffixes: list[str]) -> dict[str, tuple[str, str]]:
    """accession -> (path, suffix) for files already on disk. One key space, both sides."""
    out: dict[str, tuple[str, str]] = {}
    if not os.path.isdir(directory):
        return out
    for fn in lib.stable_sorted(os.listdir(directory)):
        for s in suffixes:
            if fn.endswith(s):
                acc = fn[: -len(s)]
                if lib.is_accession(acc):
                    out[acc] = (os.path.join(directory, fn), s)
                break
    return out


def _md5_map(ftp_base: str) -> dict[str, str]:
    """filename -> md5, from the assembly directory's md5checksums.txt. Hash the bytes."""
    url = f"{ftp_base}/md5checksums.txt".replace("ftp://", "https://")
    out: dict[str, str] = {}
    for line in _get(url).decode("utf-8", "replace").splitlines():
        parts = line.split()
        if len(parts) == 2:
            out[os.path.basename(parts[1])] = parts[0]
    return out


def _verify_gzip(path: str) -> None:
    """Decompress the whole file. gzip checks the CRC and length at the end of the stream, so a
    truncated download or an HTML error page raises here."""
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 20):
                pass
    except (OSError, EOFError, zlib.error) as e:
        raise lib.LactoError(f"{path}: not a complete gzip file ({type(e).__name__}: {e})") from e


def _borrow_or_download(acc: str, paired: str, ftp_base: str, kind: str,
                        existing: dict[str, tuple[str, str]], suffix_dl: str, remote_suffix: str) -> dict | None:
    """Return a staging row, or None if the source does not exist (PGAP may be absent)."""
    dst_dir = DST_GENOMES if kind == "genome" else DST_PGAP
    # 1. already present under the type accession -> borrow in place
    if acc in existing:
        p, _ = existing[acc]
        return {"accession": acc, "kind": kind, "origin": "borrowed",
                "path": p, "sha256": lib.sha256_file(p), "size_bytes": str(os.path.getsize(p))}
    # 2. present under the paired accession -> copy to the accession operons expects
    if paired and paired in existing:
        src, suf = existing[paired]
        dst = os.path.join(dst_dir, f"{acc}{suf}")
        if os.path.islink(src):
            raise lib.LactoError(f"{src} is a symlink; symlink trees are read-only shims")
        h0 = lib.sha256_file(src)
        with open(src, "rb") as fi, open(dst, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 20)
        if lib.sha256_file(dst) != h0:
            os.unlink(dst); raise lib.LactoError(f"copy sha mismatch {src} -> {dst}")
        return {"accession": acc, "kind": kind, "origin": "copied_from_paired",
                "path": dst, "sha256": h0, "size_bytes": str(os.path.getsize(dst))}
    # 3. PGAP is a frozen input (materialized from the snapshot before this loop), never fetched
    #    live during a build; a genome with no frozen PGAP falls back to barrnap.
    if kind == "pgap":
        return None
    # genomes are re-fetched by accession, verified against NCBI's published md5.
    if not ftp_base:
        return None
    base = ftp_base.rstrip("/")
    asm = base.rsplit("/", 1)[-1]
    remote_fn = f"{asm}{remote_suffix}"
    url = f"{base}/{remote_fn}".replace("ftp://", "https://")
    try:
        blob = _get(url)
    except lib.LactoError as e:
        if kind == "pgap":
            return None  # not every assembly has PGAP rna; barrnap will cover it
        raise lib.LactoError(f"{acc}: genome download failed: {e}") from e
    # The download is written under a temporary name and moved into place only after NCBI's md5 and
    # a full decompression pass, so a file that failed either check never sits where a later run
    # would borrow it.
    dst = os.path.join(dst_dir, f"{acc}{suffix_dl}")
    part = f"{dst}.part"
    os.makedirs(dst_dir, exist_ok=True)
    with open(part, "wb") as fo:
        fo.write(blob)
    try:
        md5 = _md5_map(base).get(remote_fn)
        if md5 is None:
            raise lib.LactoError(f"{acc}: NCBI's md5checksums.txt lists no {remote_fn}, so the download "
                                 f"cannot be verified")
        if _md5_of(part) != md5:
            raise lib.LactoError(f"{acc}: downloaded {remote_fn} md5 mismatch against NCBI's checksum")
        _verify_gzip(part)
    except Exception:
        os.unlink(part)
        raise
    os.replace(part, dst)
    return {"accession": acc, "kind": kind, "origin": "downloaded",
            "path": dst, "sha256": lib.sha256_file(dst), "size_bytes": str(os.path.getsize(dst))}


def _md5_of(path: str) -> str:
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    lib.assert_deterministic_env()
    lib.provenance(lib)

    tg = lib.read_table(f"{TABLES}/type_genomes.csv")
    n_all = len(set(tg["accession"]))
    tg = tg[tg["passes_mimag"] != "false"]  # admission gate: never stage a CheckM-rejected genome
    accs = lib.stable_sorted(set(tg["accession"]))
    print(f"type genomes: {n_all} total, {len(accs)} admitted (CheckM MIMAG) -> staging admitted only")

    raw = {r["AssemblyAccession"]: r for r in json.load(open(snapshot.path("assembly")))}
    n_frozen_pgap = snapshot.materialize_pgap(DST_PGAP)
    print(f"pgap: {n_frozen_pgap} rRNA files materialized from the frozen snapshot (read-only, never live)")
    genomes = _existing_keymap(DST_GENOMES, [".fna.gz", ".fna"])
    pgap = _existing_keymap(DST_PGAP, [".rna.fna.gz"])
    print(f"already on disk: {len(genomes)} genomes, {len(pgap)} pgap")

    def paired_of(acc: str) -> str:
        syn = (raw.get(acc, {}) or {}).get("Synonym") or {}
        for k in ("RefSeq", "Genbank"):
            v = syn.get(k)
            if v and v != acc and lib.is_accession(v):
                return v
        return ""

    rows, n_dl, n_borrow, no_pgap, abstained = [], 0, 0, [], []
    for i, acc in enumerate(accs, 1):
        ftp = (raw.get(acc, {}) or {}).get("FtpPath_Assembly", "")
        paired = paired_of(acc)
        g = _borrow_or_download(acc, paired, ftp, "genome", genomes, ".fna.gz", "_genomic.fna.gz")
        if g is None:
            # The assembly record carries no FTP path, which NCBI leaves on a suppressed or replaced
            # assembly. The genome is abstained from the pool, and its code falls back or abstains
            # downstream. A download that fails, or fails verification, stops the build instead.
            abstained.append(acc)
            continue
        rows.append(g); n_dl += g["origin"] == "downloaded"; n_borrow += g["origin"] != "downloaded"
        p = _borrow_or_download(acc, paired, ftp, "pgap", pgap, ".rna.fna.gz", "_rna_from_genomic.fna.gz")
        if p is None:
            no_pgap.append(acc)
        else:
            rows.append(p)
        if i % 100 == 0:
            print(f"  {i}/{len(accs)} staged ({n_dl} downloaded so far)")

    print(f"\ngenomes: {n_borrow} borrowed/copied, {n_dl} downloaded")
    if abstained:
        print(f"genomes UNAVAILABLE at NCBI, abstained from the pool: {len(abstained)}")
        for a in abstained[:10]:
            print(f"    {a}")
    print(f"pgap absent (barrnap fallback required): {len(no_pgap)}")
    for a in no_pgap[:10]:
        print(f"    {a}")

    origins = collections.Counter(r["origin"] for r in rows)
    print(f"origin (run log, not in the table): {dict(sorted(origins.items()))}")
    df = pd.DataFrame([{k: r[k] for k in STAGING.columns} for r in rows], columns=list(STAGING.columns))
    h = lib.write_table(df, f"{TABLES}/staging.csv", STAGING)
    total = sum(int(r["size_bytes"]) for r in rows)
    print(f"\nstaging.csv  {len(df)} rows  sha256 {h[:16]}   {total / 1e6:.1f} MB on disk")
    return 0


if __name__ == "__main__":
    sys.exit(main())
