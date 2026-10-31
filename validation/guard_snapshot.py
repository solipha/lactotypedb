#!/usr/bin/env python3
"""Guard for the snapshot pointer's byte verification. Standalone, build-only.

    python3 validation/guard_snapshot.py

The accession date and the path to each source live in CURRENT.json, written by acquire.
`snapshot.source()` re-hashes the file on disk and refuses it where the bytes no longer match
what was recorded at fetch time. This guard builds a throwaway pointer, verifies a matching
file, then tampers the file and shows the read going to FAIL.
"""

from __future__ import annotations

import atexit
import json
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lib  # noqa: E402
import snapshot  # noqa: E402


def main() -> int:
    tmp = tempfile.mkdtemp(prefix="ltdb_guard_snap_")
    atexit.register(shutil.rmtree, tmp, True)
    src = os.path.join(tmp, "lpsn_raw.json")
    with open(src, "w", encoding="utf-8") as fh:
        fh.write('{"728": {"id": 728}}')
    sha = lib.sha256_file(src)
    cur = os.path.join(tmp, "CURRENT.json")
    with open(cur, "w", encoding="utf-8") as fh:
        json.dump({"snapshot_date": "2026-01-01",
                   "sources": {"lpsn": {"date": "2026-01-01", "path": src, "sha256": sha}}}, fh)

    saved = snapshot.CURRENT
    snapshot.CURRENT = cur  # redirect the pointer at the throwaway snapshot
    try:
        s = snapshot.source("lpsn")
        if s.sha256 != sha:
            raise AssertionError("verification passed but returned the wrong hash")
        print("  PASS  a source whose bytes match its recorded sha verifies")

        with open(src, "w", encoding="utf-8") as fh:
            fh.write('{"728": {"id": 728, "tampered": true}}')  # same path, different bytes
        try:
            snapshot.source("lpsn")
        except lib.LactoError as e:
            print(f"  FAIL  a tampered snapshot file is refused, not trusted:\n         {e}")
        else:
            raise AssertionError("snapshot.source trusted the path over the bytes")
    finally:
        snapshot.CURRENT = saved

    print("guard_snapshot: matching bytes verified, tampered bytes refused.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
