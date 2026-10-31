# Validation — standalone, build-only guards

These guards exist to be **run on demand**. Each one is a standalone script under
`validation/`. **None is imported by the pipeline** (`src/`), so none can change a build
output. Each proves two things: that a specific piece of logic is correct, and that the check
for it is capable of going red. Both run in one invocation. The guard passes on real, valid data
(GREEN), then injects the exact defect it guards against and shows itself failing (RED). Without
the second half, a guard that accepted every input would print the same GREEN.

Run them all:

```bash
bash validation/run_all.sh
```

Each prints its GREEN assertions and its RED demonstration, and exits non-zero if either the
real data is wrong or the injected defect fails to trip the guard.

The pipeline's own runtime invariants are separate and live in `src/checks.py`. They are
registered through `lib.check()`, which refuses to register any check that does not fire on a
known-red input at import time, and they can be replayed with `bash src/run.sh checks --fail`.

---

## guard_rhamnosus.py — name resolution follows the correct-name link, not the form

**Asserts (GREEN):** *Lacticaseibacillus rhamnosus* and *Lactobacillus rhamnosus* both resolve to
the same code within the family, and that code is the code of the name the snapshot's own records
give as correct. LPSN has given each name as correct. The 2026-07-11 snapshot keeps *Lactobacillus
rhamnosus* (recommended for medical use) with *Lacticaseibacillus rhamnosus* as a suspended synonym,
and LPSN as fetched on 2026-10-29, a snapshot this release does not ship, gives *Lacticaseibacillus
rhamnosus*. Because LPSN has changed which name is correct, the resolver must follow
`lpsn_correct_name_id` rather than the form of the name. The guard reads which name is correct from
the records' status field, not from the resolver it tests.

**Catches (RED):** a copy of the snapshot in which the synonym's correct-name link is cut (it
points at itself). The guard fires because the synonym is then searchable to nothing. It is a
membership assertion (both names in the searchable set), a set and not a count, shown
non-vacuous.

**Run:** `python3 validation/guard_rhamnosus.py [lpsn_raw.json]` (defaults to the current
snapshot).

## guard_fromtype.py — the live relation → FromType mapping

**Asserts (GREEN):** every `relation_to_type_material` value in the live data maps to its
declared class, and "assembly from heterotypic synonym type material" never collapses into
the `type` class.

**Catches (RED):** an unknown relation token. `acquire._fromtype` raises rather than silently
bucketing it as non-type. The distinction is four-valued and must not be flattened to a
boolean. Collapsing it is how a non-type assembly is promoted to type.

**Run:** `python3 validation/guard_fromtype.py`

## guard_mimag.py — the CheckM completeness and contamination thresholds

The script keeps its name because `passes_mimag` is a deposited column and renaming it would
move every checksum in `RUN.json`. The name is historical. These are **not** the MIMAG thresholds,
which are strict `>90%` / `<5%` and scoped to metagenome-assembled and single-amplified genomes.
See `CITATIONS.md`.

**Asserts (GREEN):** two things. A genome >=90% complete and <=5% contamination is admitted, both
thresholds inclusive. A genome with no CheckM value (assumed worst) is out-ranked by a
confirmed-good genome, even where the CheckM-missing one is the better assembly (RefSeq / Complete /
higher N50), so the genome with better values replaces the missing one.

**Catches (RED):** a genome breaching *either* threshold (gate) independently (85% complete, or
8% contamination) is discarded, so its code falls back down the ladder. Each of the two
thresholds is evaluated on its own. A genome CheckM confirms below either must not contribute, and
a missing value must not be read as a silent pass.

**Run:** `python3 validation/guard_mimag.py`

## guard_ribotyper.py — the per-copy ribotyper filter is non-vacuous

**Asserts (GREEN):** a genuine type-strain 16S is classified `SSU.Bacteria` and passes.

**Catches (RED):** a same-length sequence that is not rRNA is **rejected**. In a build every
eligible copy passed ribotyper, so no build has observed the filter reject anything, and a PASS on
build data records only that ribotyper ran. This runs the exact `operons.ribotyper` the pipeline
uses and shows it rejecting a decoy.

**Run:** `python3 validation/guard_ribotyper.py` (needs ribotyper on PATH).

## guard_tier3.py — the tier-3 RefSeq NR_ join

**Asserts (GREEN):** an NR_ record filed under a name that resolves to the code, whose strain
is one of the code's LPSN type strains, and whose length is at least the length threshold, is selected.

**Catches (RED):** two refusals. An NR_ record filed under the right name but naming a **non-type
strain** is refused, the code abstaining rather than admitting an unverified, non-type sequence into
a type-strain database. A verified record below the length threshold is refused. Both restrict tier 3
to type-strain records, by testing the record's own strain field against the code's LPSN type strains
rather than accepting the name the record is filed under.

**Run:** `python3 validation/guard_tier3.py`

## guard_tier4.py — the tier-4 INSDC type-strain join

**Asserts (GREEN):** a strain-verified INSDC record is selected whether the cid is passed as a
string (as emit does) or an int, and a `/strain` of `BIEM52 = DSM 113849` matches on either
the original designation or the DSM number (the `=` split).

**Catches (RED):** a record whose `/strain` is not a type designation, one below the length
threshold, one over 1% IUPAC, and a **short/generic strain token** (`14`) that must not
false-match (the >=4-character rule). This restricts the broadest, least-curated tier to type-strain
records without the substring fragility that a name-only match would introduce.

**Run:** `python3 validation/guard_tier4.py`

## guard_snapshot.py — the accession-date pointer verifies its bytes

**Asserts (GREEN):** a source whose bytes match the sha256 recorded in CURRENT.json verifies.

**Catches (RED):** the same file, tampered after the pointer was written, is refused.
`snapshot.source()` recomputes the hash from the file on disk, including where the recorded value
was written by this build's own earlier run.

**Run:** `python3 validation/guard_snapshot.py`

## guard_manifest.py — RUN.json describes the bytes the deposit ships

**Asserts (GREEN):** every hashed file under `outputs/v1.1.0/` is named in `RUN.json`, every
`RUN.json` entry is present on disk, and each file's recomputed sha256 equals the recorded one.
Coverage is asserted as **set equality in both directions** rather than as a count. A deleted
correct row and an added spurious row leave the count unchanged. Two files
are excluded from coverage by name, and that exclusion is asserted rather than assumed. They are
`RUN.json`, which cannot hash itself, and the workbook rendering (`lactotypedb_<version>.xlsx`), which ships
but is deliberately not part of the hash contract. Both must still be present on disk.

**Catches (RED):** `--self-test` copies the deposit, appends a **single byte** to one file and
deletes another, and requires INTEGRITY to catch the first and COVERAGE the second. It also
requires the untouched copy to pass first, so a guard that failed every input would itself fail the
self-test. The real deposit is never touched.

The deposit path is imported from `src/version.py` (`OUTPUT_ROOT`), which is the one definition of
it.

**Run:** `python3 validation/guard_manifest.py` and
`python3 validation/guard_manifest.py --self-test`

## guard_reproduce.py — a rebuild is the same database

**Asserts (GREEN):** every record of `lactotypedb.fasta` in a rebuild, keyed on its name, carries
an identical 16S rRNA gene sequence to the deposited release, and every code of
`tables/representative_genome.csv`, keyed on `lpsn_id`, an identical representative-genome
accession. That pairing is the reproducibility contract. It is checked per record and per code
rather than as a count, and a name or code that occurs twice in either tree is a violation.

`staging.csv` is outside the contract. It records file-level hashes, which change with a genome
file's compression and sequence headers, so in `staging.csv` a rebuild that downloads its genomes
differs from one that reads the genome archive. No table and no FASTA record is computed from it,
and `src/finalize.py` reads it only to hash it into `RUN.json`. The two whole-genome ANI tables pair
only the admitted, non-quarantined type genomes the staging step stages, so both rebuild routes
compute them alike.

**Catches (RED):** `--self-test` requires an untouched copy to match and be accepted, and the guard
to stop on the deposit itself, on a copy made of symbolic links to it, and on a copy whose
representative-genome table lacks the `accession` column. It then makes six changes, each to its
own copy, and requires the comparison to report each with its own message. The changes are a
repeated, a dropped and a changed FASTA record, and a repeated, a dropped and a changed row of
`tables/representative_genome.csv`.

**Run:** `python3 validation/guard_reproduce.py <copy of outputs/v1.1.0>` and `python3
validation/guard_reproduce.py --self-test`. `bash src/run.sh pipeline frozen` rebuilds
`outputs/v1.1.0/` in place, so the argument is a copy made before the build (section 2 of
`README.md` at the repository root). The guard stops with exit code 2 on any argument list other
than one path or `--self-test`, when either tree lacks the FASTA or a representative-genome table
with `lpsn_id` and `accession` columns, and when the other tree's copy of either file is the
repository's own file, reached through the folder itself, a link to it, or a copy whose files are
symbolic or hard links (`cp -as`, `cp -al`). The guard would then read the repository's files twice
and pass whatever the build wrote. The messages name each tree by its path.

## guard_conspecific_benchmark.py — the false-novelty test scores non-type sequences only

**Asserts (GREEN):** `outputs/classifier/validation/conspecific_benchmark.tsv` describes the
sequences of `family_conspecifics.fasta` under their labels, its benchmark rows are exactly those
from assemblies the release neither designates as type material nor quarantines, recomputed from
`type_genomes.csv` and `qc_contaminated_genomes.csv` rather than read from the table's own flags,
and each sequence's closest species is its closest seed's and one whose seed admits the assembly at
ANI >= 95%. All copies of one assembly carry the same closest seed. Where the `stackebrandtcurves`
output, its RefSeq 16S database and `data/classifier/seeds.txt` are on the machine, each assembly's
closest seed is recomputed from that output and `benchmark_ani_pairs.tsv`, the pairs the campaign
never computed, and the guard reports SKIP for this check where they are absent.

**Catches (RED):** scoring every sequence of the conspecific set (filter d), which admits the type
material the search returns, a type-material row planted as `benchmark=yes`, the filter's first-seed
labels in place of the closest species, and, with the campaign output, closest seeds taken per 16S
copy from the seeds whose search returned that copy.

**Run:** `python3 validation/guard_conspecific_benchmark.py`

## guard_unassigner_patch_inert.py — the Unassigner patch changes no call under the pinned vsearch

**Not run by `run_all.sh`.** It executes the amplicon classifier's tools, which live in the
`ltdb_classifier` environment rather than the build's, and it needs a checkout of the pinned
`unassigner` commit. `run_all.sh` names it rather than skipping it silently.

`workflow/patches/unassigner_1.1.1_installed.patch` exists because vsearch 2.30.1 serialises
corrupt `qrow`/`trow` alignment rows (upstream regression #618), which upstream Unassigner reads as
sound wherever it does not crash. vsearch fixed #618 in 2.30.5 and this build pins 2.31.0, so the
patch should change nothing here. That is a claim about behaviour, and this guard measures it.

**Asserts (GREEN):** a pristine and a patched checkout of the pinned commit, classifying the same
queries against the same reference, return byte-identical output tables. Both query geometries the
article reports are run: the 460 full-length type-strain sequences, and the 460 V3-V4 fragments
against the full-length reference, which is the shape the worked example passes.

**Catches (RED):** two ways. The two trees are compared against `workflow/env/tool_bytes.tsv` first
and the stock tree is required to differ from the recorded patched hashes, so a patch that failed
to apply reports FAIL rather than two identical trees agreeing. And the guard refuses to run under
any vsearch but the pinned one, because under a vsearch carrying #618 the output comparison is the
failure the patch was written for rather than a defect in the guard.

**Run:** `conda activate ltdb_classifier && python validation/guard_unassigner_patch_inert.py`.
`TOOLS_DIR` overrides where the pinned checkout is read from; without one the upstream repository
is cloned.
