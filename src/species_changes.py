#!/usr/bin/env python3
"""Say which species a release gained and lost against the release before it.

    python3 src/species_changes.py OLD_RELEASE NEW_RELEASE [--old-version NAME] [--new-version NAME]
                                   [--old-released YYYY-MM-DD] [--new-released YYYY-MM-DD] [--table changes.tsv]

OLD_RELEASE and NEW_RELEASE are release folders, such as outputs/<version>, or outputs/<date> of a build from newer
data. Each holds tables/codes.csv, tables/synonyms.csv and RUN.json. The block for CHANGELOG.md and the front page goes
to standard output, and --table writes one row per change. Run it from the folder of the repository.

A name is followed by its LPSN record number and, where the record number changed, by the synonym links of the new
release. A name that left and is a homotypic synonym of a name of the new release was renamed. It counts as neither
removed nor added. A name that left and is a heterotypic synonym was united with another species. A name without a link
is no longer listed.

The run stops where the species added, removed and united do not explain the two species counts.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from genomes import species_of  # noqa: E402


def rows(path: str) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load(folder: str) -> dict:
    """The names, synonym links and data date of one release."""
    codes = rows(os.path.join(folder, "tables", "codes.csv"))
    synonyms = rows(os.path.join(folder, "tables", "synonyms.csv"))
    with open(os.path.join(folder, "RUN.json"), encoding="utf-8") as fh:
        accessed = json.load(fh)["locked_snapshot_date"]
    return {"codes": {c["lpsn_id"]: c for c in codes}, "synonyms": synonyms, "accessed": accessed,
            "species": species_of(codes, synonyms)}


def compare(old: dict, new: dict) -> list[dict]:
    """One row per name that was added, renamed, united with another or is no longer listed."""
    link = {s["syn_name"]: s for s in new["synonyms"]}
    current = {c["name"]: i for i, c in new["codes"].items()}
    out, renamed_to = [], set()
    for i, c in old["codes"].items():
        if i in new["codes"]:
            if new["codes"][i]["name"] != c["name"]:
                out.append({"change": "renamed", "old_name": c["name"], "new_name": new["codes"][i]["name"], "old_id": i, "new_id": i})
            continue
        s = link.get(c["name"])
        if s and s["correct_name"] in current and s["relation"] == "homotypic":
            renamed_to.add(current[s["correct_name"]])
            out.append({"change": "renamed", "old_name": c["name"], "new_name": s["correct_name"], "old_id": i,
                        "new_id": current[s["correct_name"]]})
        elif s and s["correct_name"] in current and s["relation"] == "heterotypic":
            out.append({"change": "united", "old_name": c["name"], "new_name": s["correct_name"], "old_id": i,
                        "new_id": current[s["correct_name"]]})
        else:
            out.append({"change": "no longer listed", "old_name": c["name"], "new_name": "", "old_id": i, "new_id": "",
                        "note": s["relation"] if s else ""})
    for i, c in new["codes"].items():
        if i not in old["codes"] and i not in renamed_to:
            out.append({"change": "added", "old_name": "", "new_name": c["name"], "old_id": "", "new_id": i})
    for r in out:
        r.setdefault("note", "")
        r["rank"] = (new["codes"].get(r["new_id"]) or old["codes"][r["old_id"]])["rank"]
        r["old_species"] = old["species"].get(r["old_id"], "")
        r["new_species"] = new["species"].get(r["new_id"], "")
    return sorted(out, key=lambda r: (r["change"], r["new_name"] or r["old_name"]))


def species_level(old: dict, new: dict, changes: list[dict]) -> dict:
    """The species that were added, removed, renamed and united. A species is removed where no name of it goes on."""
    before, after = set(old["species"].values()), set(new["species"].values())
    renamed = sorted({(r["old_species"], r["new_species"]) for r in changes
                      if r["change"] == "renamed" and r["old_species"] != r["new_species"]})
    united = sorted({(r["old_species"], r["new_species"]) for r in changes
                     if r["change"] == "united" and r["old_species"] not in after})
    gone = {a for a, _ in renamed} | {a for a, _ in united}
    return {"added": sorted(after - before - {b for _, b in renamed}), "removed": sorted(before - after - gone),
            "renamed": renamed, "united": united, "n_old": len(before), "n_new": len(after)}


def explained(sp: dict) -> bool:
    """Whether the species added, removed and united account for the two species counts."""
    return sp["n_old"] + len(sp["added"]) - len(sp["removed"]) - len(sp["united"]) == sp["n_new"]


def italic(name: str) -> str:
    """A name in Markdown, with the rank word upright."""
    return " subsp. ".join(f"*{part}*" for part in name.split(" subsp. "))


def day(iso: str) -> str:
    return datetime.date.fromisoformat(iso).strftime("%-d %B %Y") if iso else "-"


def listing(items: list[str]) -> str:
    return ", ".join(items) if items else "none"


def species_lines(sp: dict) -> list[str]:
    """The three lines on species, which the front page carries as well."""
    return [
        f"- **Species added ({len(sp['added'])}):** {listing([italic(s) for s in sp['added']])}",
        f"- **Species removed ({len(sp['removed']) + len(sp['united'])}):** "
        + listing([italic(s) for s in sp["removed"]] + [f"{italic(x)} (united with {italic(y)})" for x, y in sp["united"]]),
        f"- **Species renamed ({len(sp['renamed'])}):** " + listing([f"{italic(x)} is now {italic(y)}" for x, y in sp["renamed"]]),
    ]


def block(old: dict, new: dict, changes: list[dict], old_version: str, new_version: str, old_released: str = "",
          new_released: str = "") -> str:
    sp = species_level(old, new, changes)
    names = [r for r in changes if r["change"] == "renamed" and (r["old_species"], r["new_species"]) not in sp["renamed"]]
    lost = [r for r in changes if r["change"] == "no longer listed" and r["rank"] == "subspecies" and r["old_species"] not in sp["removed"]]
    gained = [r for r in changes if r["change"] == "added" and r["rank"] == "subspecies" and r["new_species"] not in sp["added"]]
    lines = [
        f"### Species added and removed since {old_version}", "",
        f"| | {old_version} | {new_version} |", "|---|---|---|",
        f"| Released | {day(old_released)} | {day(new_released)} |",
        f"| LPSN and NCBI data accessed | {day(old['accessed'])} | {day(new['accessed'])} |",
        f"| Species | {sp['n_old']} | {sp['n_new']} |",
        f"| Type strains | {len(old['codes'])} | {len(new['codes'])} |", "",
        *species_lines(sp),
    ]
    other = [f"{italic(r['old_name'])} is now {italic(r['new_name'])}" for r in names] \
        + [f"{italic(r['new_name'])} is new" for r in gained] + [f"{italic(r['old_name'])} is no longer listed" for r in lost]
    if other:
        lines.append(f"- **Other changes of names and subspecies ({len(other)}):** " + listing(other))
    return "\n".join(lines) + "\n"


def main(argv: list[str]) -> int:
    p = argparse.ArgumentParser(description="Say which species a release gained and lost against the release before it.")
    p.add_argument("old")
    p.add_argument("new")
    p.add_argument("--old-version")
    p.add_argument("--new-version")
    p.add_argument("--old-released", default="")
    p.add_argument("--new-released", default="")
    p.add_argument("--table")
    a = p.parse_args(argv)
    old, new = load(a.old), load(a.new)
    changes = compare(old, new)
    sp = species_level(old, new, changes)
    if not explained(sp):
        sys.exit(f"FATAL: {sp['n_old']} species + {len(sp['added'])} added - {len(sp['removed'])} removed - "
                 f"{len(sp['united'])} united is not {sp['n_new']}. Look at the names with --table.")
    if a.table:
        with open(a.table, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, ["change", "rank", "old_name", "new_name", "old_species", "new_species", "old_id", "new_id", "note"],
                               delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(changes)
    sys.stdout.write(block(old, new, changes, a.old_version or os.path.basename(os.path.normpath(a.old)),
                           a.new_version or os.path.basename(os.path.normpath(a.new)), a.old_released, a.new_released))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
