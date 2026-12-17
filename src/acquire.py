#!/usr/bin/env python3
"""Live acquisition. The only place in this tree that touches the network.

    bash src/run.sh acquire lpsn         LPSN. Walks the family from record 728.
    bash src/run.sh acquire assembly     NCBI. Live assembly_summary, scoped by taxid subtree,
                                         written as esummary-shaped assembly_raw.json.
    bash src/run.sh acquire nucleotide   NCBI. Fetches the 16S accessions LPSN names.
    bash src/run.sh acquire refseq_nr    NCBI. The RefSeq 16S records of the family.
    bash src/run.sh acquire insdc_16s    NCBI. 16S records of type strains LPSN gives no accession for.
    bash src/run.sh acquire ncbi_ani     NCBI. The rows of its ANI report for the family.
    bash src/run.sh acquire all          every source, in dependency order.

Credentials arrive as environment variables, sourced by run.sh from a file outside the
tree. They are never written into a command, never logged, and never stored in an output.

**No date is hard-coded here.** Each step reads the accession date from the clock at fetch
time (legitimate provenance) and stamps it, with the file's sha256, into CURRENT.json via
`snapshot.write_source`. The build never reads the network; it reads the dated snapshot the
pointer names.

Assembly metadata comes from the FTP assembly_summary (which preserves
`relation_to_type_material`) plus NCBI Datasets for ContigN50 and the CheckM values, not from the
NCBI Assembly esummary (db=assembly), whose docsums do not carry FromType, ContigN50 or Synonym.
Both are mapped into the exact esummary record shape the build consumes, so nothing downstream
changes.
"""

from __future__ import annotations

import collections
import functools
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

import pandas as pd

import lib
import schemas
import snapshot
import sources
import version

USER_AGENT = {"User-Agent": f"lactotypedb/{version.VERSION}"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ASM_SUMMARY = "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS"
LACTOBACILLACEAE_TAXID = 33958
FAMILY_LPSN_ID = 728

# A 16S rRNA gene record. Anything far outside this is a contig, not a gene.
MIN_16S, MAX_16S = 1000, 2000


@functools.cache
def _today() -> str:
    """The accession date: the day the fetch began, in UTC. One run has one date, so a fetch that passes midnight
    stays one snapshot. Each manifest records the time its own source was read."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%d")


def _key() -> str:
    k = os.environ.get("NCBI_API_KEY", "")
    if not k:
        raise lib.LactoError("NCBI_API_KEY is not in the environment")
    return k


def _get(url: str, data: bytes | None = None, tries: int = 4, absent_ok: bool = False) -> bytes | None:
    """The bytes at `url`. absent_ok: None where the server answers that the file does not exist (404). Every other
    answer is no evidence of absence."""
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=USER_AGENT)
            with urllib.request.urlopen(req, timeout=120) as r:
                if r.status != 200:
                    raise lib.LactoError(f"{url.split('?')[0]}: HTTP {r.status}")
                return r.read()
        except Exception as e:  # noqa: BLE001
            if absent_ok and getattr(e, "code", None) == 404:
                return None
            if attempt == tries - 1:
                raise lib.LactoError(f"{url.split('?')[0]}: {e}") from e
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def _efetch(ids: list[str], rettype: str) -> str:
    """The Nucleotide records of `ids`, as text. NCBI can answer with fewer records, or with an error text, under
    HTTP status 200, so the records are counted."""
    q = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(ids), "rettype": rettype, "retmode": "text",
                                "api_key": _key()}).encode()
    n = 0
    for attempt in range(4):
        txt = _get(f"{EUTILS}/efetch.fcgi", data=q).decode("utf-8", "replace")
        n = len(re.findall("^>" if rettype == "fasta" else "^LOCUS ", txt, re.M))
        if n == len(ids):
            time.sleep(0.12)
            return txt
        time.sleep(2 ** attempt)
    raise lib.LactoError(f"NCBI returned {n} of {len(ids)} records. Run the fetch again.")


def _lines(url: str, headers: dict | None = None):
    """The lines of a large file, as they arrive. A connection that ends early raises here, because a loop over the
    response stops there as if the file were complete, and the rows after it would be missing without a message."""
    with urllib.request.urlopen(urllib.request.Request(url, headers=USER_AGENT), timeout=900) as resp:
        if headers is not None:
            headers.update(resp.headers)
        want, got = resp.headers.get("Content-Length"), 0
        for raw in resp:
            got += len(raw)
            yield raw.decode("utf-8", "replace").rstrip("\r\n")
    if want is not None and got != int(want):
        raise lib.LactoError(f"{url}: {got:,} of {int(want):,} bytes arrived. Run the fetch again.")


def _write_manifest(source: str, date: str, paths: list[str], extra: dict) -> None:
    man = {
        "source": source,
        "snapshot_date": date,
        "acquisition_method": "api",
        "retrieved_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "files": [
            {"path": os.path.basename(p), "sha256": lib.sha256_file(p), "size_bytes": os.path.getsize(p)}
            for p in lib.stable_sorted(paths)
        ],
        **extra,
    }
    d = os.path.dirname(paths[0])
    with open(f"{d}/manifest.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(man, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"  manifest: {d}/manifest.json")


def _parse_fasta(txt: str):
    head, buf = None, []
    for line in txt.split("\n"):
        line = line.rstrip("\r")
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(buf)
            head, buf = line[1:], []
        elif line:
            buf.append(line)
    if head is not None:
        yield head, "".join(buf)


# --------------------------------------------------------------------------------------
# lpsn: walk the family from record 728, by parent id
# --------------------------------------------------------------------------------------


def acquire_lpsn() -> int:
    """Walk Lactobacillaceae from record 728, by parent id. Never trust a name search.

    `advanced_search?taxon-name=` is a substring match and returns out-of-family records.
    Every record is fetched and its `lpsn_parent_id` chain must reach 728. The query is a
    hint for which ids to fetch; the parent chain is the rule for which ids to keep.
    """
    import lpsn as lpsn_pkg

    date = _today()
    frozen = f"{snapshot.FROZEN_ROOT}/{date}"
    cl = lpsn_pkg.LpsnClient(os.environ["LPSN_USER"], os.environ["LPSN_PASS"])
    print("authenticated against LPSN")
    records: dict[int, dict] = {}

    def fetch(ids: list[int]) -> None:
        ids = [i for i in ids if i not in records]
        for k in range(0, len(ids), 50):
            chunk = ids[k : k + 50]
            cl.search(id=";".join(str(i) for i in chunk))
            for r in cl.retrieve():
                if isinstance(r, dict) and "id" in r:
                    records[r["id"]] = r
            if (k // 50) % 20 == 0:
                print(f"  fetched {len(records)} records")
            time.sleep(0.15)
        missing = [i for i in ids if i not in records]
        lib.require(not missing, f"LPSN returned no record for {len(missing)} of {len(ids)} ids, e.g. {missing[:5]}. "
                                 "Run the fetch again.")

    fetch([FAMILY_LPSN_ID])
    if FAMILY_LPSN_ID not in records:
        raise lib.LactoError("record 728 did not come back; the walk has no root")
    print(f"root: {records[FAMILY_LPSN_ID]['full_name']} (id {FAMILY_LPSN_ID})")

    def ids_for(**q) -> list[int]:
        """Run an advanced_search and return its ids.

        A zero-row response raises. The API answers a malformed query the same way it answers a
        true absence, so the two are indistinguishable from the result alone.
        """
        n = cl.search(**q)
        if not n:
            raise lib.LactoError(
                f"advanced_search {q} returned zero rows. Several APIs answer a malformed "
                f"query with HTTP 200 and no results, so this is not evidence of absence."
            )
        res = cl.result.get("results") or []
        out = [int(i) for i in res]
        while cl.result.get("next"):
            cl.result = cl.do_api_call(cl.result["next"])
            out += [int(i) for i in (cl.result.get("results") or [])]
        print(f"  advanced_search {q} -> {len(out)} ids (count said {n})")
        lib.require(len(out) == n, f"LPSN announced {n} records for {q} and returned {len(out)}. Run the fetch again.")
        return out

    genus_ids = ids_for(category="genus")
    fetch(genus_ids)
    genera = [i for i in genus_ids if records.get(i, {}).get("lpsn_parent_id") == FAMILY_LPSN_ID]
    print(f"genus records fetched {len(genus_ids)}; lpsn_parent_id == 728: {len(genera)}")
    if not genera:
        raise lib.LactoError("no genus is parented by 728; the walk cannot proceed")

    species: list[int] = []
    subsp: list[int] = []
    n_candidates = 0
    for gi in genera:
        gname = records[gi]["full_name"]
        cand = ids_for(taxon_name=gname)
        n_candidates += len(cand)
        fetch(cand)
        kept = [i for i in cand if records.get(i, {}).get("lpsn_parent_id") == gi
                and records[i]["category"] == "species"]
        species += kept
        print(f"    {gname:<26} candidates {len(cand):>5}  species kept {len(kept):>3}")
    sset = set(species)
    for i, r in records.items():
        if r.get("category") == "subspecies" and r.get("lpsn_parent_id") in sset:
            subsp.append(i)

    print(f"\ncandidates returned by the substring searches: {n_candidates}")
    print(f"kept after the lpsn_parent_id test: {len(genera)} genera, {len(species)} species, "
          f"{len(subsp)} subspecies")
    discarded = n_candidates - len(species) - len(subsp)
    print(f"discarded as out-of-family or wrong rank: {discarded}")
    if discarded <= 0:
        raise lib.LactoError(
            "the substring search discarded nothing, so the parent test was never exercised. "
            "Either the search is not a substring match, or the filter is not wired in."
        )

    live = {i: records[i] for i in [FAMILY_LPSN_ID] + genera + species + subsp}
    os.makedirs(f"{frozen}/lpsn", exist_ok=True)
    p = f"{frozen}/lpsn/lpsn_raw.json"
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({str(k): live[k] for k in lib.stable_sorted(live)}, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(f"\n{p}  {len(live)} records  sha256 {lib.sha256_file(p)[:16]}")
    _write_manifest("lpsn", date, [p], {"source_url": "https://api.lpsn.dsmz.de/fetch/728",
                                        "traversal": "advanced_search by category, filtered on lpsn_parent_id",
                                        "n_records": len(live)})
    snapshot.write_source("lpsn", date, p)

    # ---- completeness gate: does the new walk hold every record the previous one held? ----
    _completeness_gate(live, date)
    return 0


def _completeness_gate(live: dict[int, dict], date: str) -> None:
    """Compare the fresh walk against the previously-recorded LPSN snapshot, if any.

    New records are expected, because LPSN grows. A record present in the previous snapshot and
    absent now is reported loudly and examined, because a dropped record and a truncated walk
    produce the same shortfall.
    """
    prev = None
    cur = snapshot.load_current()
    for s in cur.get("sources", {}).values():
        if s.get("date") and s["date"] != date and "lpsn_raw.json" in s.get("path", ""):
            prev = s["path"]
    # fall back to any earlier dated lpsn snapshot on disk
    if prev is None:
        cands = lib.stable_sorted(
            os.path.join(snapshot.FROZEN_ROOT, d, "lpsn", "lpsn_raw.json")
            for d in os.listdir(snapshot.FROZEN_ROOT)
            if d != date and os.path.isdir(os.path.join(snapshot.FROZEN_ROOT, d))
            and os.path.exists(os.path.join(snapshot.FROZEN_ROOT, d, "lpsn", "lpsn_raw.json"))
        )
        prev = cands[-1] if cands else None
    if prev is None:
        print("\ncompleteness gate: no earlier LPSN snapshot to compare against (first walk).")
        return
    print("\n" + "=" * 78)
    old = sources.load_lpsn(prev)
    print(f"completeness gate vs {prev}: {len(old)} records    live {date}: {len(live)} records")
    only_old = lib.stable_sorted(set(old) - set(live))
    only_new = lib.stable_sorted(set(live) - set(old))
    print(f"  in LIVE only: {len(only_new)}    in PREVIOUS only: {len(only_old)}")
    for i in only_old[:40]:
        print(f"    DROPPED {i:<8} {old[i]['category']:<11} {old[i]['full_name']!r}")
    if only_old:
        print(f"  {len(only_old)} records vanished since {prev}. Investigate before trusting the walk.")


# --------------------------------------------------------------------------------------
# assembly: live assembly_summary -> esummary-shaped assembly_raw.json
# --------------------------------------------------------------------------------------

# A relation_to_type_material token is mapped to the esummary FromType vocabulary the build
# consumes. The three type-bearing strings are byte-identical in both vocabularies, so they
# pass through and the type/neotype/heterotypic distinctions are preserved. Anything else is
# routed by its declared class; a truly unknown token raises, never silently drops.
_CLASS_TO_FROMTYPE = {
    "type": "assembly from type material",
    "homotypic_synonym_type": "assembly from type material",   # LPSN intersection decides in classify
    "heterotypic_synonym_type": "assembly from heterotypic synonym type material",
    "non_type": "",
}


def _fromtype(rel: str) -> str:
    if rel == "na":
        return ""
    if rel in schemas.FROM_TYPE:
        return rel  # identical string; preserves 'assembly designated as neotype'
    cls = lib.enum_value(rel, schemas.RELATION_TO_TYPE_MATERIAL, "relation_to_type_material")
    return _CLASS_TO_FROMTYPE[cls]


def _row_to_esummary(row: dict) -> dict:
    """One scoped assembly_summary row -> the esummary record shape the build reads."""
    acc = lib.norm_accession(row["assembly_accession"])
    paired = (row.get("gbrs_paired_asm") or "").strip()
    paired = paired if lib.is_accession(paired) else ""
    if acc.startswith("GCF_"):
        refseq, genbank = acc, (paired if paired.startswith("GCA_") else "")
    else:
        genbank, refseq = acc, (paired if paired.startswith("GCF_") else "")
    return {
        "AssemblyAccession": acc,
        "Organism": row["organism_name"],
        "FromType": _fromtype(row["relation_to_type_material"]),
        "AssemblyStatus": row["assembly_level"],
        "ContigN50": "",              # enriched below for the type cohort (Datasets)
        "CheckmCompleteness": "",     # enriched below (NCBI Datasets checkm_info, CheckM v1)
        "CheckmContamination": "",    # '' where NCBI holds no CheckM value -> admission 'unknown'
        "RefSeq_category": row["refseq_category"],
        "Taxid": row["taxid"],
        "SpeciesTaxid": row["species_taxid"],
        "Synonym": {"Genbank": genbank, "RefSeq": refseq, "Similarity": row.get("paired_asm_comp", "")},
        "FtpPath_Assembly": (row.get("ftp_path") or "").rstrip("/"),
    }


def _datasets_enrich(accs: list[str]) -> dict[str, dict]:
    """accession -> {contig_n50, completeness, contamination} from NCBI Datasets (CheckM v1).

    An assembly with no CheckM value at NCBI returns completeness=None, which becomes admission 'unknown'
    downstream. Datasets skips an accession it does not hold, so every accession is looked for in the answer.
    """
    exe = shutil.which("datasets")
    if not exe:
        raise lib.LactoError(
            "`datasets` CLI is not on PATH; it supplies the NCBI v1 CheckM values the genome "
            "admission gate needs."
        )
    out: dict[str, dict] = {}
    for i in range(0, len(accs), 100):
        chunk = accs[i : i + 100]
        p = subprocess.run([exe, "summary", "genome", "accession", *chunk, "--as-json-lines"],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise lib.LactoError(f"datasets exited {p.returncode}: {p.stderr[:300]}")
        for line in p.stdout.splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            ck = r.get("checkm_info") or {}
            st = r.get("assembly_stats") or {}
            out[r["accession"]] = {
                "contig_n50": st.get("contig_n50"),
                "completeness": ck.get("completeness"),
                "contamination": ck.get("contamination"),
            }
        print(f"  datasets {min(i + 100, len(accs))}/{len(accs)}")
    missing = lib.stable_sorted(set(accs) - set(out))
    lib.require(not missing, f"NCBI Datasets returned no record for {len(missing)} of {len(accs)} genomes, e.g. "
                             f"{missing[:5]}. Run the fetch again.")
    return out


def _stream_summaries(taxids: set[str]) -> tuple[list[dict], list[str]]:
    rows: dict[str, dict] = {}
    header: list[str] = []
    for which in ("refseq", "genbank"):
        url = f"{ASM_SUMMARY}/assembly_summary_{which}.txt"
        print(f"streaming {url}")
        kept = seen = 0
        header = []
        for line in _lines(url):
            if line.startswith("#assembly_accession"):
                header = line.lstrip("#").split("\t")
                continue
            if not line or line.startswith("#"):
                continue
            if not header:
                raise lib.LactoError(f"{url}: a data line preceded the header")
            seen += 1
            f = line.split("\t")
            if len(f) < len(header):
                continue
            rec = dict(zip(header, f))
            # Scope on the taxid columns, never on the organism name.
            if rec["taxid"] not in taxids and rec["species_taxid"] not in taxids:
                continue
            acc = rec["assembly_accession"]
            lib.norm_accession(acc)
            rows.setdefault(lib.accession_core(acc), {})[acc] = rec
            kept += 1
        lib.require_nonempty(range(kept), f"{url} names no assembly of the family")
        print(f"  {which}: {seen} rows scanned, {kept} in the taxid subtree; "
              f"cumulative accession cores {len(rows)}")

    # GCA and GCF of one assembly share a numeric core. Deduplicate on the core, keeping RefSeq.
    deduped = []
    for core in lib.stable_sorted(rows):
        cands = rows[core]
        pick = next((a for a in lib.stable_sorted(cands) if a.startswith("GCF_")), lib.stable_sorted(cands)[0])
        deduped.append(cands[pick])
    print(f"\naccessions after GCA/GCF dedup on the numeric core: {len(deduped)}")
    return deduped, header


def _subtree_taxids() -> set[str]:
    key = _key()
    out: set[str] = set()
    retstart = 0
    while True:
        q = urllib.parse.urlencode({
            "db": "taxonomy", "term": f"txid{LACTOBACILLACEAE_TAXID}[Subtree]", "retmode": "json",
            "retmax": 100000, "retstart": retstart, "api_key": key,
        })
        j = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))
        ids = j["esearchresult"]["idlist"]
        out.update(ids)
        total = int(j["esearchresult"]["count"])
        retstart += len(ids)
        print(f"  taxids {len(out)}/{total}")
        if not ids or retstart >= total:
            break
        time.sleep(0.12)
    if not out or len(out) != total:
        raise lib.LactoError(
            f"the taxid subtree query returned {len(out)} of {total} rows. A malformed query and an empty "
            "subtree produce the same response, so the scope cannot be established from this result.")
    return out


def _freeze_pgap_tar(src_dir: str, out_path: str) -> None:
    """Tar the per-accession PGAP rRNA files deterministically (sorted names, fixed mtime and
    ownership) so the frozen archive is byte-reproducible across machines and re-acquisitions."""
    subprocess.run(
        ["tar", "--sort=name", "--mtime=2020-01-01 00:00:00Z", "--owner=0", "--group=0",
         "--numeric-owner", "--format=gnu", "-cf", out_path, "-C", src_dir, "."],
        check=True)


def acquire_assembly() -> int:
    """Scope by the taxid subtree, matched on the taxid columns rather than the organism name.

    Writes two files. assembly_raw.json carries the esummary record shape the build reads.
    assembly_summary_scoped.tsv carries the scoped FTP rows the conversion was made from, as the
    human-readable record of what NCBI served on the snapshot date.

    The TSV is also the input on one path. Where today's TSV is already on disk, the rows are read
    back from it instead of re-walking the FTP summary, so a same-day re-run converts the same rows
    rather than a fresh pull. The frozen reproduction path does not reach that branch, because it
    reads assembly_raw.json.
    """
    date = _today()
    frozen = f"{snapshot.FROZEN_ROOT}/{date}"
    os.makedirs(f"{frozen}/ncbi_assembly", exist_ok=True)

    tsv = f"{frozen}/ncbi_assembly/assembly_summary_scoped.tsv"
    if os.path.exists(tsv):
        print(f"reusing today's scoped snapshot already on disk: {tsv}")
        import csv as _csv
        with open(tsv) as fh:
            deduped = list(_csv.DictReader(fh, delimiter="\t"))
        header = list(deduped[0].keys()) if deduped else []
    else:
        taxids = _subtree_taxids()
        print(f"txid{LACTOBACILLACEAE_TAXID} subtree: {len(taxids)} taxids")
        deduped, header = _stream_summaries(taxids)
        with open(f"{tsv}.part", "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(header) + "\n")
            for r in deduped:
                fh.write("\t".join(r.get(c, "") for c in header) + "\n")
        os.replace(f"{tsv}.part", tsv)      # a file under its own name is whole, because a run on the same day reads it back
        print(f"{tsv}  sha256 {lib.sha256_file(tsv)[:16]}")

    # ---- convert to esummary shape ----------------------------------------------------
    recs = [_row_to_esummary(r) for r in deduped]
    by_class = collections.Counter(sources.from_type_class(r["FromType"]) for r in recs)
    print(f"\nrelation_to_type_material -> FromType class: {dict(sorted(by_class.items()))}")

    # ---- enrich the type cohort with contig-N50 and CheckM (NCBI v1) from Datasets -----
    # The gate needs NCBI's CheckM completeness/contamination;
    # Datasets returns both those and contig-N50 in one call, so the rank and the admission
    # gate draw from the same fetch.
    type_recs = [r for r in recs
                 if sources.from_type_class(r["FromType"]) in ("type", "heterotypic_synonym_type")]
    accs = [r["AssemblyAccession"] for r in type_recs]
    print(f"fetching contig-N50 and CheckM (v1) for {len(accs)} type-cohort assemblies from NCBI Datasets ...")
    ds = _datasets_enrich(accs)
    by_acc = {r["AssemblyAccession"]: r for r in type_recs}
    got_n50 = 0
    for acc, d in ds.items():
        r = by_acc.get(acc)
        if r is None:
            continue
        # Each value is stored independently: a completeness with no contamination still
        # decides the completeness gate (a genome at 80% is rejected however clean it is).
        if d["contig_n50"] is not None:
            r["ContigN50"] = str(d["contig_n50"])
            got_n50 += 1
        if d["completeness"] is not None:
            r["CheckmCompleteness"] = str(d["completeness"])
        if d["contamination"] is not None:
            r["CheckmContamination"] = str(d["contamination"])
    print(f"  contig-N50 resolved {got_n50}/{len(accs)}")

    p = f"{frozen}/ncbi_assembly/assembly_raw.json"
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(sorted(recs, key=lambda r: r["AssemblyAccession"]), fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(f"{p}  {len(recs)} records  sha256 {lib.sha256_file(p)[:16]}")
    _write_manifest("ncbi_assembly", date, [p, tsv],
                    {"source_url": ASM_SUMMARY, "taxid_subtree": LACTOBACILLACEAE_TAXID,
                     "n_assemblies": len(recs), "contig_n50_resolved": got_n50})
    snapshot.write_source("assembly", date, p)

    # ---- freeze the PGAP rRNA for the type cohort ------------------------------------
    # PGAP annotations are the one build input that is not immutable by accession (NCBI revises or
    # drops them), so they are frozen here alongside the assembly metadata. The build reads
    # this frozen copy and never fetches PGAP live; genomes stay re-fetchable by accession.
    import tempfile
    pgap_dir = f"{frozen}/pgap"
    os.makedirs(pgap_dir, exist_ok=True)
    n_pgap = 0
    with tempfile.TemporaryDirectory() as tmp:
        for r in type_recs:
            acc, ftp = r["AssemblyAccession"], r.get("FtpPath_Assembly", "")
            if not ftp:
                continue
            base = ftp.rstrip("/").replace("ftp://", "https://")
            url = f"{base}/{base.rsplit('/', 1)[-1]}_rna_from_genomic.fna.gz"
            blob = _get(url, absent_ok=True)
            if blob is None:
                continue  # not every assembly has PGAP rRNA; barrnap covers those at build time
            with open(os.path.join(tmp, f"{acc}.rna.fna.gz"), "wb") as fh:
                fh.write(blob)
            n_pgap += 1
            if n_pgap % 100 == 0:
                print(f"  pgap {n_pgap} fetched")
        ptar = f"{pgap_dir}/pgap.tar"
        _freeze_pgap_tar(tmp, ptar)
    print(f"{ptar}  PGAP rRNA for {n_pgap}/{len(accs)} type-cohort assemblies  "
          f"sha256 {lib.sha256_file(ptar)[:16]}")
    _write_manifest("pgap", date, [ptar],
                    {"source_url": "assembly ftp_path/_rna_from_genomic.fna.gz",
                     "targets": len(accs), "verified": n_pgap})
    snapshot.write_source("pgap", date, ptar)

    lib.require_nonempty(
        [r for r in recs if sources.from_type_class(r["FromType"]) == "type"],
        "no assembly mapped to the 'type' class. Either the relation_to_type_material field was "
        "not parsed, or the whole cohort is non-type",
    )
    return 0


# --------------------------------------------------------------------------------------
# nucleotide: the 16S accessions LPSN names
# --------------------------------------------------------------------------------------


def acquire_nucleotide() -> int:
    """Fetch, by accession, the 16S records LPSN publishes for the in-scope codes.

    Reads the current LPSN snapshot the pointer names, so a code fetched into today's walk
    has its accession fetched too. LPSN's `molecules` publishes INSDC primary accessions;
    the sequence bytes come from NCBI Nucleotide.
    """
    date = _today()
    frozen = f"{snapshot.FROZEN_ROOT}/{date}"
    src = snapshot.path("lpsn")
    print(f"reading codes from {src}")
    lpsn = sources.load_lpsn(src)
    idx = sources.LpsnIndex(lpsn)
    wanted: dict[str, list[str]] = collections.defaultdict(list)
    for cid, rec in idx.in_scope.items():
        a = idx.lpsn_16s(cid)
        if a:
            wanted[a].append(rec["full_name"])
    accs = lib.stable_sorted(wanted)
    print(f"in-scope codes: {len(idx.in_scope)}   with an LPSN 16S accession: {len(accs)} distinct")

    got: dict[str, tuple[str, str]] = {}
    for i in range(0, len(accs), 100):
        for head, seq in _parse_fasta(_efetch(accs[i : i + 100], "fasta")):
            got[head.split()[0].split(".")[0]] = (head.split()[0], re.sub(r"\s+", "", seq).upper())
        print(f"  fetched {min(i + 100, len(accs))}/{len(accs)}")

    missing = lib.stable_sorted({a.split(".")[0] for a in accs} - set(got))
    if missing:
        raise lib.LactoError(
            f"{len(missing)} accessions returned no record: {missing[:10]}. "
            f"A malformed efetch query returns HTTP 200 with zero rows."
        )

    oversize = lib.stable_sorted(a for a in got if not (MIN_16S <= len(got[a][1]) <= MAX_16S))
    for a in oversize:
        print(f"  NOT a gene-length record ({len(got[a][1])} nt), excluded: {a}")

    usable = {a: v for a, v in got.items() if a not in set(oversize)}
    os.makedirs(f"{frozen}/lpsn_16s", exist_ok=True)
    fa = f"{frozen}/lpsn_16s/lpsn_16s.fasta"
    h = lib.write_fasta([(v[0], v[1]) for v in usable.values()], fa, wrap=60)
    print(f"\n{fa}  {len(usable)} sequences  sha256 {h[:16]}")
    _write_manifest("ncbi_nucleotide", date, [fa],
                    {"source_url": f"{EUTILS}/efetch.fcgi?db=nuccore&rettype=fasta",
                     "requested": len(accs), "written": len(usable),
                     "excluded_not_gene_length": oversize})
    snapshot.write_source("nucleotide", date, fa)
    return 0


def acquire_refseq_nr() -> int:
    """Fetch the family's RefSeq NR_ curated 16S: the tier-3 fallback source.

    One search for every RefSeq-curated rRNA in the txid33958 subtree, then efetch the
    FASTA, keeping only the '16S ribosomal RNA' records. The defline already carries the
    organism and the source strain, which is all tier 3 needs to join by exact name and
    verify the type strain. Nothing here decides which code uses which record; that join is
    made in emit.py, against LPSN.
    """
    date = _today()
    frozen = f"{snapshot.FROZEN_ROOT}/{date}"
    key = _key()
    term = (f"txid{LACTOBACILLACEAE_TAXID}[Organism:exp] AND biomol_rRNA[PROP] "
            f"AND srcdb_refseq[PROP]")
    uids: set[str] = set()
    retstart = 0
    while True:
        q = urllib.parse.urlencode({"db": "nuccore", "term": term, "retmode": "json",
                                    "retmax": 5000, "retstart": retstart, "api_key": key})
        j = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))
        ids = j["esearchresult"]["idlist"]
        total = int(j["esearchresult"]["count"])
        uids.update(ids)
        retstart += len(ids)
        print(f"  refseq rRNA uids {len(uids)}/{total}")
        if not ids or retstart >= total:
            break
        time.sleep(0.12)
    if not uids or len(uids) != total:
        raise lib.LactoError(
            f"the RefSeq rRNA search returned {len(uids)} of {total} rows. A malformed nuccore query returns "
            "HTTP 200 with no results, so a query error looks the same as a true absence."
        )

    got: list[tuple[str, str]] = []
    ordered = lib.stable_sorted(uids)
    for i in range(0, len(ordered), 200):
        for head, seq in _parse_fasta(_efetch(ordered[i : i + 200], "fasta")):
            if "16S ribosomal RNA" in head:
                got.append((head, re.sub(r"\s+", "", seq).upper()))
        print(f"  fetched {min(i + 200, len(ordered))}/{len(ordered)}")

    os.makedirs(f"{frozen}/refseq_nr", exist_ok=True)
    fa = f"{frozen}/refseq_nr/refseq_nr_16s.fasta"
    h = lib.write_fasta(got, fa, wrap=60)
    print(f"\n{fa}  {len(got)} 16S records  sha256 {h[:16]}")
    _write_manifest("refseq_nr", date, [fa],
                    {"source_url": f"{EUTILS}/efetch.fcgi?db=nuccore", "search_term": term,
                     "rrna_uids": len(uids), "sixteen_s_written": len(got)})
    snapshot.write_source("refseq_nr", date, fa)
    return 0


# --------------------------------------------------------------------------------------
# insdc_16s: tier-4 type-strain 16S from INSDC, verified by /strain
# --------------------------------------------------------------------------------------


# The shortest type-strain 16S kept below the full-length gate, a chosen value. It can carry one amplicon region
# with both primer sites. src/fallback.py tests each region and its length on its own.
MIN_PARTIAL_16S = 300


def _best_insdc_16s(ids: list[str], ts_norm: set[str], names_code) -> tuple | None:
    """The best type-strain 16S among `ids`, from the bytes NCBI serves."""
    return _choose_insdc_16s(_efetch(ids, "gb"), ts_norm, names_code)


def _choose_insdc_16s(gb: str, ts_norm: set[str], names_code) -> tuple | None:
    """(accession, strain, type-material flag, sequence) of the best record in GenBank text `gb`:
    full length first, then NCBI-flagged type material, then fewest IUPAC, then longest, then lowest
    accession.

    A record qualifies only if a strain number of >= 4 characters in its /strain is one of the code's LPSN type
    designations (lib.strain_numbers on both sides, never a substring) and it is <= 1% IUPAC.
    `names_code(name)` says whether a name resolves to this code ("code"), to another code of its
    species ("species"), to another taxon ("other") or to nothing ("absent"). Laboratory strain codes
    recur between species (YZ01 is a strain of Lactobacillus nasalidis and one of Limosilactobacillus
    fermentum), so a record of another species is dropped. Its species is the one NCBI's type-material flag
    names, or without a flag the one it is filed under. A record below the full-length gate qualifies only
    where the flag names this code. emit.py never admits it to the reference, and fallback.py may cut
    regions from it.
    """
    from operons import MIN_16S_LEN

    cands = []
    for blk in gb.split("\n//\n"):
        acc = re.search(r"VERSION\s+(\S+)", blk)
        strn = re.search(r'/strain="([^"]+)"', blk)
        flag = re.search(r'/type_material="([^"]+)"', blk)
        org = re.search(r"^  ORGANISM\s+(.+)$", blk, re.M)
        tm = bool(flag)
        name = (re.sub(r"^.*?type strain of\s+", "", re.sub(r"\s+", " ", flag.group(1))) if flag
                else org.group(1).strip() if org else "")
        owner = names_code(name)
        if owner == "other":
            continue
        seq = "".join(re.findall(r"^\s+\d+\s+([acgtnryswkmbdhv ]+)$", blk, re.M)).replace(" ", "").upper()
        if not acc or not strn or not seq:
            continue
        namb = sum(1 for c in seq if c not in "ACGT")
        full = len(seq) >= MIN_16S_LEN
        partial = len(seq) >= MIN_PARTIAL_16S and tm and owner == "code"
        if ((ts_norm & lib.strain_numbers(strn.group(1))) and (full or partial)
                and namb <= sources.MAX_DEPOSITED_IUPAC_FRACTION * len(seq)):
            cands.append((0 if full else 1, 0 if tm else 1, namb, -len(seq), acc.group(1),
                          strn.group(1), tm, seq))
    if not cands:
        return None
    cands.sort(key=lambda x: x[:5])
    _, _, _, _, acc, strain, tm, seq = cands[0]
    return acc, strain, tm, seq


def acquire_insdc_16s() -> int:
    """Tier-4: an INSDC 16S from the type strain for every in-scope code LPSN gives no 16S
    accession, verified by /strain against LPSN's type designations. Below RefSeq NR_ in the
    ladder: it reaches type-strain 16S that LPSN does not point to and RefSeq has not curated.

    Every candidate is confined to the txid33958 subtree and matched by exact normalised /strain
    intersection (never a substring), on designations >= 4 characters (a shorter token is too
    generic to trust). It is re-verified
    at consumption in emit, which refuses a record below the full-length gate. Such a record serves
    the per-region fallback alone.
    """
    date = _today()
    frozen = f"{snapshot.FROZEN_ROOT}/{date}"
    key = _key()
    idx = sources.LpsnIndex(sources.load_lpsn(snapshot.path("lpsn")))
    targets = {cid: rec for cid, rec in idx.in_scope.items() if not idx.lpsn_16s(cid)}
    print(f"tier-4 targets (in-scope codes with no LPSN 16S accession): {len(targets)}")

    rows, seqs = [], {}
    for cid in lib.stable_sorted(targets):
        rec = targets[cid]
        toks = lib.stable_sorted(t for t in sources.type_strain_names(rec) if len(re.sub(r"\s+", "", t)) >= 4)
        ts_norm = {x for x in lib.strain_numbers(";".join(toks)) if len(x) >= 4}
        if not toks:
            continue
        term = ("(" + " OR ".join(f'"{t}"[All Fields]' for t in toks) +
                f") AND 16S ribosomal RNA[Title] AND txid{LACTOBACILLACEAE_TAXID}[Organism:Subtree]")
        q = urllib.parse.urlencode({"db": "nuccore", "term": term, "retmode": "json",
                                    "retmax": 100, "api_key": key})
        found = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))["esearchresult"]
        ids = found["idlist"]
        if int(found["count"]) > len(ids):
            print(f"  {rec['full_name']}: {found['count']} records carry one of its strain names, the first {len(ids)} are read")
        time.sleep(0.15)
        if not ids:
            continue

        def names_code(name: str, cid=cid, full_name=rec["full_name"]) -> str:
            _ids, rid, how = idx.lookup_name(name)
            if how == "absent":
                return "absent"
            if rid == cid:
                return "code"
            same = rid is not None and idx.in_scope[rid]["full_name"].split()[:2] == full_name.split()[:2]
            return "species" if same else "other"

        best = _best_insdc_16s(ids, ts_norm, names_code)
        time.sleep(0.15)
        if best is None:
            continue
        acc, strain, tm, seq = best
        seqs[acc] = seq
        rows.append({"lpsn_id": str(cid), "name": rec["full_name"], "accession": acc,
                     "strain": strain, "length": str(len(seq)), "type_material": "true" if tm else "false"})
        print(f"    {rec['full_name']:<44} {acc} {len(seq)}nt strain={strain!r} type_material={tm}")

    os.makedirs(f"{frozen}/insdc_16s", exist_ok=True)
    fa = f"{frozen}/insdc_16s/insdc_16s.fasta"
    h = lib.write_fasta([(acc, seqs[acc]) for acc in lib.stable_sorted(seqs)], fa, wrap=60)
    meta = f"{frozen}/insdc_16s/insdc_16s.csv"
    lib.write_table(pd.DataFrame(rows, columns=list(schemas.INSDC_16S.columns)), meta, schemas.INSDC_16S)
    print(f"\n{fa}  {len(seqs)} sequences  sha256 {h[:16]}")
    print(f"{meta}  {len(rows)} verified type-strain records")
    _write_manifest("insdc_16s", date, [fa, meta],
                    {"source_url": f"{EUTILS}/efetch.fcgi?db=nuccore", "targets": len(targets),
                     "verified": len(rows)})
    snapshot.write_source("insdc_16s", date, fa)
    return 0


# --------------------------------------------------------------------------------------
# ncbi_ani: each assembly's ANI to its closest type genome, from NCBI's own comparison
# --------------------------------------------------------------------------------------


def acquire_ncbi_ani() -> int:
    """Keep the rows of NCBI's ANI report that name an assembly of the current assembly snapshot.

    NCBI compares every prokaryote assembly with all type genomes and rewrites the report nightly
    (README_ANI_report_prokaryotes.txt). The file is about 1 GB, so it is read as a stream and only the
    family's rows are frozen, as served. The manifest records when NCBI wrote the file.
    """
    date = snapshot.snapshot_date()
    if date != _today():
        raise lib.LactoError(f"the assembly snapshot is of {date}; run `acquire assembly` and `acquire ncbi_ani` on one day")
    cores = {lib.accession_core(r["AssemblyAccession"]) for r in sources.load_assemblies(snapshot.path("assembly"))}
    url = f"{ASM_SUMMARY}/ANI_report_prokaryotes.txt"
    print(f"streaming {url}")
    header, kept, seen, sent = None, {}, 0, {}
    for line in _lines(url, sent):
        if line.startswith("#"):
            if "genbank-accession" in line:
                header = line.lstrip("# ").split("\t")
            continue
        if header is None:
            raise lib.LactoError(f"{url}: a data line preceded the header")
        seen += 1
        f = line.split("\t")
        if lib.is_accession(f[0]) and (core := lib.accession_core(f[0])) in cores:
            lib.require(len(f) == len(header) and core not in kept, f"{url}: unexpected row for {f[0]}")
            kept[core] = line
    written = sent.get("Last-Modified", "")
    lib.require_nonempty(kept, f"{url} names no assembly of the snapshot")
    print(f"  {seen} rows read, {len(kept)} of the {len(cores)} assemblies of the snapshot; file of {written}")
    d = f"{snapshot.FROZEN_ROOT}/{date}/ncbi_ani"
    os.makedirs(d, exist_ok=True)
    p = f"{d}/ani_report_scoped.tsv"
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        fh.writelines(kept[c] + "\n" for c in lib.stable_sorted(kept))
    _write_manifest("ncbi_ani", date, [p], {"source_url": url, "source_last_modified": written,
                                            "targets": len(cores), "verified": len(kept)})
    snapshot.write_source("ncbi_ani", date, p)
    return 0


def main(argv: list[str]) -> int:
    lib.assert_deterministic_env()
    lib.provenance(lib)
    step = argv[0] if argv else ""
    steps = {"nucleotide": acquire_nucleotide, "lpsn": acquire_lpsn,
             "assembly": acquire_assembly, "refseq_nr": acquire_refseq_nr,
             "insdc_16s": acquire_insdc_16s, "ncbi_ani": acquire_ncbi_ani}
    if step == "all":
        # dependency order: the walk, then assemblies, then the accessions the walk names
        acquire_lpsn()
        acquire_assembly()
        acquire_ncbi_ani()
        acquire_nucleotide()
        acquire_refseq_nr()
        acquire_insdc_16s()
        print(f"\nCURRENT.json now points at snapshot {snapshot.snapshot_date()}")
        return 0
    if step not in steps:
        print(f"usage: acquire {{{'|'.join(steps)}|all}}", file=sys.stderr)
        return 2
    return steps[step]()


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
