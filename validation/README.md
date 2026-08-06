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

**Asserts (GREEN):** *Lacticaseibacillus rhamnosus* (the 2020 combination, filed by LPSN as a
suspended synonym) and *Lactobacillus rhamnosus* (the correct name LPSN retained, recommended
for medical use) both resolve to the same code within the family, and that code is the retained name.
This is the one name in the family where the correct name and the modern combination point
opposite ways, so the resolver follows `lpsn_correct_name_id` rather than the form of the name.

**Catches (RED):** a copy of the snapshot in which the modern combination's correct-name link
is cut (it points at itself). The guard fires because the modern name is then searchable to
nothing. It is a membership assertion (both names in the searchable set), a set and not a
count, shown non-vacuous.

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
move every checksum in `RUN.json`. The name is historical. These are **not** the MIMAG bounds,
which are strict `>90%` / `<5%` and scoped to metagenome-assembled and single-amplified genomes.
See `CITATIONS.md`.

**Asserts (GREEN):** two things. A genome >=90% complete and <=5% contamination is admitted, both
boundaries inclusive. A genome with no CheckM value (assumed worst) is out-ranked by a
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
is one of the code's LPSN type strains, and whose length is at least the length floor, is selected.

**Catches (RED):** two refusals. An NR_ record filed under the right name but naming a **non-type
strain** is refused, the code abstaining rather than admitting an unverified, non-type sequence into
a type-strain database. A verified record below the length floor is refused. Both keep tier 3
type-anchored, by testing the record's own strain field against the code's LPSN type strains rather
than accepting the name the record is filed under.

**Run:** `python3 validation/guard_tier3.py`

## guard_tier4.py — the tier-4 INSDC type-strain join

**Asserts (GREEN):** a strain-verified INSDC record is selected whether the cid is passed as a
string (as emit does) or an int, and a `/strain` of `BIEM52 = DSM 113849` matches on either
the original designation or the DSM number (the `=` split).

**Catches (RED):** a record whose `/strain` is not a type designation, one below the length
floor, one over 1% IUPAC, and a **short/generic strain token** (`14`) that must not
false-match (the >=4-character rule). This keeps the broadest, least-curated tier type-anchored
without the substring fragility that a name-only match would introduce.

**Run:** `python3 validation/guard_tier4.py`

## guard_snapshot.py — the accession-date pointer verifies its bytes

**Asserts (GREEN):** a source whose bytes match the sha256 recorded in CURRENT.json verifies.

**Catches (RED):** the same file, tampered after the pointer was written, is refused.
`snapshot.source()` recomputes the hash from the file on disk, including where the recorded value
was written by this build's own earlier run.

**Run:** `python3 validation/guard_snapshot.py`

## guard_manifest.py — RUN.json describes the bytes the deposit ships

**Asserts (GREEN):** every hashed file under `outputs/v1.0.0/` is named in `RUN.json`, every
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

**Asserts (GREEN):** every record in a rebuild carries an identical 16S rRNA gene sequence and an
identical representative-genome accession to the deposited release. That pairing is the
reproducibility contract, and it is checked per record rather than as a count.

The contract is deliberately narrower than byte-identity. `staging.csv` records file-level hashes
that move with a genome's compression or format, and the whole-genome ANI tables move when a
re-fetched GenBank assembly is revised in place. Neither changes the database, so neither is part
of the contract.

**Catches (RED):** `--self-test` changes one 16S sequence and requires the comparison to report it,
having first required an untouched copy to pass.

**Run:** `python3 validation/guard_reproduce.py <rebuilt output root>` and
`python3 validation/guard_reproduce.py --self-test`. The argument is the tree to compare against
the deposit. `README_REPRODUCE.md` in the Zenodo deposit passes an unmodified copy of
`outputs/v1.0.0/` after rebuilding in place.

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
