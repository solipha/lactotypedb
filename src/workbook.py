#!/usr/bin/env python3
"""The main tables as one workbook, outputs/<version>/lactotypedb_<version>.xlsx, one sheet for each of SHEETS.

    bash src/run.sh workbook        (also runs inside `run.sh pipeline`, before finalize)

It is a rendering: it adds nothing to the tables and is left out of RUN.json. It is written deterministically (see
_save_deterministic). openpyxl is needed only here. Where it is absent the build goes on and prints how to install it.
"""
from __future__ import annotations

import csv
import datetime
import io
import os
import re
import sys
import zipfile

import snapshot

OUT = snapshot.OUT                    # the active build's output root (outputs/<version> or <date>)
XLSX = f"{OUT}/lactotypedb_{snapshot.BUILD_ID}.xlsx"

_FIXED_DT = datetime.datetime(2020, 1, 1, 0, 0, 0)   # a constant stamp, so the .xlsx is reproducible
_FIXED_ISO = "2020-01-01T00:00:00Z"


def _save_deterministic(wb, path):
    """Write the workbook so two runs on the same locked environment produce byte-identical
    output. openpyxl otherwise stamps the wall-clock into docProps/core.xml and into every ZIP
    member's modification time; both are pinned here, and members are written in sorted order.
    Order and time are the two classic sources of a non-reproducible artefact, and removing both
    lets the .xlsx ship in version control without churn. It is still a rendering, so it is not
    hashed into RUN.json; the tables are the reproducibility contract."""
    wb.properties.created = _FIXED_DT
    wb.properties.modified = _FIXED_DT
    buf = io.BytesIO()
    wb.save(buf)
    buf.seek(0)
    with zipfile.ZipFile(buf, "r") as src:
        names = sorted(src.namelist())
        blobs = {n: src.read(n) for n in names}
    if "docProps/core.xml" in blobs:                 # pin the timestamp inside the XML too
        xml = blobs["docProps/core.xml"].decode("utf-8")
        for tag in ("created", "modified"):
            xml = re.sub(rf"(<dcterms:{tag}[^>]*>)[^<]+(</dcterms:{tag}>)",
                         rf"\g<1>{_FIXED_ISO}\g<2>", xml)
        blobs["docProps/core.xml"] = xml.encode("utf-8")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as dst:
        for n in names:
            zi = zipfile.ZipInfo(n, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o644 << 16
            dst.writestr(zi, blobs[n])


SHEETS = (       # title, file, what it holds. The columns are those of the file.
    ("Type strains", "type_strains.csv", "One row per type strain. The table to open first."),
    ("Genomes", "genomes.csv", "Every genome assembly of the family at NCBI. ANI, coverage, match status and taxonomy "
                               "check are NCBI's."),
    ("Species by region", "species_by_region.csv", "How far each species differs from the closest other one in each "
                                                   "amplicon region. 0 differences: the same sequence."),
    ("ANI", "tables/ani_between_type_strains.csv", "fastANI between the type genomes, in both directions, with the "
                                                   "part of each genome that aligns."),
    ("Synonyms", "tables/synonyms.csv", "The other names in LPSN, and the correct name each one leads to."),
    ("Type genomes", "tables/type_genome_ranking.csv", "The genomes of each type strain that pass the CheckM limits. `rank` "
                                                       "is the order of selection, and `selected` marks the one in use."),
    ("16S copies", "tables/operons.csv", "Every 16S copy found in these genomes, with its coordinates."),
    ("Set aside", "tables/qc_contaminated_genomes.csv", "Type genomes not used, because they hold a 16S copy from "
                                                        "outside the family."),
)


def _value(v):
    """A cell of a CSV table as a number where it is one, so a spreadsheet can sort and filter it. Digits with a
    leading zero stay text."""
    if re.fullmatch(r"0|[1-9]\d*", v):
        return int(v)
    return float(v) if re.fullmatch(r"(0|[1-9]\d*)\.\d+", v) else (v or None)


def build_workbook():
    """Write SHEETS and a sheet of notes to outputs/<version>/lactotypedb_<version>.xlsx."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("  workbook SKIPPED: openpyxl is not installed. Run `conda install -n lactotypedb openpyxl` and then "
              "`bash src/run.sh workbook`.", file=sys.stderr)
        return
    wb = Workbook()
    notes = wb.active
    notes.title = "Read me"
    for title, fp, text in SHEETS:
        with open(f"{OUT}/{fp}", newline="", encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        ws = wb.create_sheet(title)
        for row in rows:
            ws.append([_value(v) for v in row])
        for c in range(1, len(rows[0]) + 1):
            ws.cell(1, c).font, ws.cell(1, c).fill = Font(bold=True), PatternFill("solid", fgColor="E1E0D9")
            widest = max(len(r[c - 1]) for r in rows[:400])
            ws.column_dimensions[get_column_letter(c)].width = min(max(widest + 2, 9), 46)
        ws.freeze_panes = "B2"
        ws.auto_filter.ref = ws.dimensions
        print(f"      {title:<18} {len(rows) - 1:>6} rows x {len(rows[0])} columns")
    for line in [f"LactoTypeDB {snapshot.BUILD_ID}", "",
                 f"The main tables as one workbook. LPSN, NCBI and INSDC data accessed on {snapshot.snapshot_date()}.",
                 "The README.md beside this file describes the columns of the first four sheets. Every sheet is one CSV file of "
                 "the release:", ""]:
        notes.append([line])
    for title, fp, text in SHEETS:
        notes.append([title, fp, text])
    for col, width in zip("ABC", (20, 40, 110)):
        notes.column_dimensions[col].width = width
    _save_deterministic(wb, XLSX)
    print(f"  {os.path.relpath(XLSX)}")


def main():
    build_workbook()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
