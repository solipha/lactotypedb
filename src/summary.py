#!/usr/bin/env python3
"""The coverage/provenance summary table: one row per metric, every value recomputed
from the build outputs rather than entered by an operator. This is the table the figures and the
reported counts are drawn from at write time. It stores no threshold and no date;
only derived counts.
"""

from __future__ import annotations

import collections
import sys

import lib
import snapshot

SUMMARY = lib.schema(
    "deliverables_summary",
    columns=["metric", "value", "detail"],
    key=["metric"],
)


def _counter(series) -> str:
    return "; ".join(f"{k}={v}" for k, v in sorted(collections.Counter(series).items()))


def main() -> int:
    lib.assert_deterministic_env()
    t = snapshot.TABLES
    codes = lib.read_table(f"{t}/codes.csv")
    synonyms = lib.read_table(f"{t}/synonyms.csv")
    assemblies = lib.read_table(f"{t}/assemblies.csv")
    ledger = lib.read_table(f"{t}/genome_ledger.csv")
    type_genomes = lib.read_table(f"{t}/type_genomes.csv")
    reps = lib.read_table(f"{t}/representatives.csv")

    per_code = collections.Counter(type_genomes["lpsn_id"])
    tg_dist = collections.Counter(per_code.values())
    represented = set(reps["lpsn_id"])
    all_codes = set(codes["lpsn_id"])
    admitted = type_genomes[type_genomes["passes_mimag"] != "false"]
    admitted_codes = set(admitted["lpsn_id"])

    rows = [
        ("codes_total", str(len(codes)), _counter(codes["rank"])),
        ("synonyms_total", str(len(synonyms)), _counter(synonyms["relation"])),
        ("assemblies_total", str(len(assemblies)), ""),
        ("ledger_labels", "", _counter(ledger["label"])),
        ("type_genomes_total", str(len(type_genomes)), ""),
        ("type_genomes_checkm", "", _counter(type_genomes["passes_mimag"])),
        ("type_genomes_checkm_rejected", str(int((type_genomes["passes_mimag"] == "false").sum())),
         "CheckM confirms below MIMAG -> code falls back"),
        ("codes_with_type_genome", str(len(per_code)), "any quality"),
        ("codes_with_admitted_type_genome", str(len(admitted_codes)), "passes the MIMAG admission gate"),
        ("codes_lost_to_checkm", str(len(per_code) - len(admitted_codes)),
         "had a type genome, none admitted -> fall back"),
        ("codes_without_type_genome", str(len(all_codes) - len(per_code)), "LPSN 16S / RefSeq NR_ fallback"),
        ("type_genomes_per_code", "", "; ".join(f"{k}:{v}" for k, v in sorted(tg_dist.items()))),
        ("representatives_total", str(len(reps)), _counter(reps["source"])),
        ("representatives_by_source", "", _counter(reps["source"])),
        ("codes_abstaining", str(len(all_codes - represented)), "no type-anchored 16S in any tier"),
    ]
    df = __import__("pandas").DataFrame(rows, columns=list(SUMMARY.columns))
    h = lib.write_table(df, f"{snapshot.OUT}/deliverables_summary.csv", SUMMARY)
    print(f"deliverables_summary.csv  {len(df)} metrics  sha256 {h[:16]}")
    for m, v, d in rows:
        print(f"    {m:<28} {v:<8} {d}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
