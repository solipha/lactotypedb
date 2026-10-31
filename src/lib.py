#!/usr/bin/env python3
"""Primitives for the LactoTypeDB build.

Nothing in this module is specific to Lactobacillaceae. Every primitive here guards
against a silent failure of one exact shape: each fails loudly, and each has an input in
`test_lib.py` on which it is observed to fail.

The contract of this module is that a wrong number cannot leave it quietly.
"""

from __future__ import annotations

import atexit
import collections
import gzip
import hashlib
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from typing import Any, Callable, Iterable, Mapping, Sequence

import pandas as pd

# --------------------------------------------------------------------------------------
# Errors. Distinct types, so a caller cannot catch one and swallow another.
# --------------------------------------------------------------------------------------


class LactoError(Exception):
    """Base. Never caught broadly anywhere in this tree."""


class EnvironmentError_(LactoError):
    """The interpreter is not configured for a reproducible run."""


class AccessionError(LactoError):
    """An identifier that fails its own format is a bug, not a row to skip."""


class EnumError(LactoError):
    """A value outside the declared vocabulary. Never silently bucketed."""


class SchemaError(LactoError):
    """A table's columns are not the columns that were declared."""


class MergeContractError(LactoError):
    """A merge dropped rows its caller did not declare."""


class DeterminismError(LactoError):
    """Something that would make two runs differ byte for byte."""


class CheckFailed(LactoError):
    """A registered invariant failed. This is the *intended* failure of a check."""


class VacuousCheck(LactoError):
    """A check that cannot go to FAIL on any declared input."""


# --------------------------------------------------------------------------------------
# Reproducible environment (pinned hash seed; no wall clock in a deposited artefact)
# --------------------------------------------------------------------------------------


def assert_deterministic_env() -> None:
    """Refuse to build unless set iteration and byte collation are pinned."""
    seed = os.environ.get("PYTHONHASHSEED")
    if seed != "0":
        raise EnvironmentError_(
            f"PYTHONHASHSEED={seed!r}, expected '0'. Set iteration order would reach "
            f"a deposited artefact. Run through src/run.sh."
        )
    loc = os.environ.get("LC_ALL")
    if loc != "C":
        raise EnvironmentError_(f"LC_ALL={loc!r}, expected 'C'. Byte collation is not pinned.")


# A deposited artefact carries no wall-clock time. These names have writers and no readers.
_WALLCLOCK_COLUMN = re.compile(
    r"(?i)^(timestamp|generated_at|created_at|run_at|runtime|run_time|wallclock|now|today)$"
)


def forbid_wallclock_columns(columns: Iterable[str]) -> None:
    bad = sorted(c for c in columns if _WALLCLOCK_COLUMN.match(c))
    if bad:
        raise DeterminismError(
            f"wall-clock columns in a deposited artefact: {bad}. Run time belongs in the run log."
        )


def stable_sorted(xs: Iterable[Any]) -> list:
    """Every set iteration that can reach an output goes through here."""
    return sorted(xs)


SCRATCH = os.environ.get("LTDB_SCRATCH", "/tmp/ltdb_operons")


def run_scratch(prefix: str) -> str:
    """A new folder under SCRATCH ($LTDB_SCRATCH, default /tmp/ltdb_operons), removed when the
    process exits, so two builds on one computer never write into the same folder and a build leaves
    none behind."""
    os.makedirs(SCRATCH, exist_ok=True)
    d = tempfile.mkdtemp(prefix=prefix, dir=SCRATCH)
    atexit.register(shutil.rmtree, d, True)
    return d


# --------------------------------------------------------------------------------------
# Hashing. Every verdict about a file's identity is recomputed from its bytes, including where a
# recorded hash for the same file is already on hand.
# --------------------------------------------------------------------------------------


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: str | os.PathLike) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_seq(seq: str) -> str:
    """Sequence identity: case-folded, whitespace-free. Two names for one sequence must collide."""
    return sha256_bytes(re.sub(r"\s+", "", seq).upper().encode("ascii"))


# --------------------------------------------------------------------------------------
# Identifiers. Validate against the format *before* joining.
# --------------------------------------------------------------------------------------

ACCESSION_RE = re.compile(r"^GC[AF]_\d+\.\d+$")


def norm_accession(s: Any) -> str:
    """Return `s` unchanged if it is a well-formed assembly accession. Otherwise raise.

    Deliberately does not repair. A damaged id that is silently repaired may collide with
    a correctly spelled id already present, giving one object two keys.
    """
    if not isinstance(s, str):
        raise AccessionError(f"accession is {type(s).__name__}, not str: {s!r}")
    t = s.strip()
    if t != s:
        raise AccessionError(f"accession carries surrounding whitespace: {s!r}")
    if not ACCESSION_RE.match(t):
        raise AccessionError(f"accession fails {ACCESSION_RE.pattern}: {s!r}")
    return t


def is_accession(s: Any) -> bool:
    return isinstance(s, str) and bool(ACCESSION_RE.match(s))


def accession_core(s: str) -> str:
    """The numeric core, shared by the GCA and GCF records of one assembly.

    GCA_000014425.1 and GCF_000014425.1 -> '000014425'. Deduplicate on this, never on the
    accession, or every percentage inflates.
    """
    return norm_accession(s).split("_", 1)[1].split(".", 1)[0]


def canon_pair(a: str, b: str) -> tuple[str, str]:
    """(A,B) and (B,A) are one observation. Call at ingest, before anything counts."""
    return tuple(sorted((a, b)))  # type: ignore[return-value]


# --------------------------------------------------------------------------------------
# Enums. Four-valued fields are not booleans.
# --------------------------------------------------------------------------------------


def enum_value(raw: Any, allowed: Mapping[str, Any] | Sequence[str], field: str) -> Any:
    """Map a raw token through a *closed* vocabulary. An unseen token raises.

    If NCBI adds a fifth value to `relation_to_type_material`, this crashes rather than
    quietly bucketing it with the wrong four.
    """
    if isinstance(allowed, Mapping):
        if raw not in allowed:
            raise EnumError(
                f"{field}: unknown value {raw!r}; declared vocabulary is "
                f"{stable_sorted(allowed)!r}"
            )
        return allowed[raw]
    if raw not in allowed:
        raise EnumError(f"{field}: unknown value {raw!r}; declared vocabulary is {list(allowed)!r}")
    return raw


# --------------------------------------------------------------------------------------
# Schema. Declared before the data exists.
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Schema:
    name: str
    columns: tuple[str, ...]
    key: tuple[str, ...]  # must be unique; also the total sort order

    def empty(self) -> pd.DataFrame:
        """An empty table still has its header."""
        return pd.DataFrame({c: pd.Series(dtype="object") for c in self.columns})


_SCHEMAS: dict[str, Schema] = {}


def schema(name: str, columns: Sequence[str], key: Sequence[str]) -> Schema:
    if name in _SCHEMAS:
        raise SchemaError(f"schema {name!r} declared twice")
    cols = tuple(columns)
    if len(set(cols)) != len(cols):
        raise SchemaError(f"schema {name!r} has duplicate columns")
    missing = [k for k in key if k not in cols]
    if missing:
        raise SchemaError(f"schema {name!r} key {missing} not among its columns")
    forbid_wallclock_columns(cols)
    s = Schema(name, cols, tuple(key))
    _SCHEMAS[name] = s
    return s


# --------------------------------------------------------------------------------------
# Reading. Normalise line endings on ingest and assert LF.
# --------------------------------------------------------------------------------------


def read_text_lf(path: str | os.PathLike) -> str:
    """Read bytes, fold CRLF to LF, and refuse a lone CR.

    Python's csv module in text mode hides the carriage return; every shell tool sees it.
    A filter that matches zero rows on a file whose bytes you have not inspected is a bug.
    """
    raw = open(path, "rb").read()
    # Staged assemblies arrive from NCBI gzipped and are kept that way (stage.py writes
    # `<acc>.fna.gz`), so every reader of a staged genome must cope with both forms. Detected on
    # the magic bytes rather than the extension: a file's name is a claim about its bytes, and
    # only the bytes settle it.
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    text = raw.replace(b"\r\n", b"\n")
    if b"\r" in text:
        i = text.index(b"\r")
        raise LactoError(f"{path}: lone CR at byte {i}; line endings are not recoverable")
    return text.decode("utf-8")


GENOME_DIR = "data/genomes"


def staged_genome_path(acc: str, genome_dir: str = GENOME_DIR) -> str | None:
    """The staged assembly for `acc`, gzipped or not, or None if it is not staged.

    Every reader of a staged genome calls this function. stage.py keeps a download as
    `<acc>.fna.gz`, and the genome archive holds some assemblies uncompressed as `<acc>.fna`, so a
    reader that accepts one form alone reports a staged genome as absent.
    """
    for ext in (".fna.gz", ".fna"):
        p = f"{genome_dir}/{acc}{ext}"
        if os.path.exists(p):
            return p
    return None


def read_table(path: str | os.PathLike) -> pd.DataFrame:
    """Every field a string. Empty stays empty; it never becomes NaN.

    `keep_default_na=False` is load-bearing: NCBI's `FromType` uses '' for "not type
    material", and 'NA' is a legal strain token. Either would become NaN by default and
    a four-valued enum would lose a value at read time.
    """
    df = pd.read_csv(
        io.StringIO(read_text_lf(path)),
        dtype=str,
        keep_default_na=False,
        na_filter=False,
    )
    return df


def assert_lf(path: str | os.PathLike) -> None:
    if b"\r" in open(path, "rb").read():
        raise LactoError(f"{path}: contains CR")


# --------------------------------------------------------------------------------------
# Writing. LF, sorted, explicit columns, no index, no timestamp.
# --------------------------------------------------------------------------------------


def write_table(df: pd.DataFrame, path: str | os.PathLike, sch: Schema) -> str:
    """Write `df` as `sch`. Returns the sha256 of the bytes written.

    Refuses: a column set that is not the declared set; any NaN; a non-unique key (whose
    ties would be broken by input order, making the artefact irreproducible); any
    wall-clock column.
    """
    have, want = set(df.columns), set(sch.columns)
    if have != want:
        raise SchemaError(
            f"{sch.name}: columns differ from schema. "
            f"missing={stable_sorted(want - have)} unexpected={stable_sorted(have - want)}"
        )
    forbid_wallclock_columns(df.columns)

    out = df.loc[:, list(sch.columns)].copy()

    if len(out) and out.isna().any().any():
        bad = stable_sorted(out.columns[out.isna().any()].tolist())
        raise SchemaError(f"{sch.name}: NaN in columns {bad}; a missing value must be explicit")

    for c in sch.columns:
        if len(out) and not all(isinstance(v, str) for v in out[c]):
            offenders = {type(v).__name__ for v in out[c] if not isinstance(v, str)}
            raise SchemaError(
                f"{sch.name}.{c}: non-str values {stable_sorted(offenders)}. Format at the call "
                f"site so float repr cannot vary between runs."
            )

    if len(out):
        dup = out.duplicated(subset=list(sch.key), keep=False)
        if dup.any():
            ex = out.loc[dup, list(sch.key)].head(5).to_dict("records")
            raise SchemaError(
                f"{sch.name}: key {sch.key} is not unique ({int(dup.sum())} rows). "
                f"Ties would be broken by input order. examples={ex}"
            )
        out = out.sort_values(list(sch.key), kind="mergesort").reset_index(drop=True)

    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    out.to_csv(path, index=False, columns=list(sch.columns), lineterminator="\n", encoding="utf-8")
    assert_lf(path)
    return sha256_file(path)


def write_fasta(records: Iterable[tuple[str, str]], path: str | os.PathLike, wrap: int = 0) -> str:
    """Deterministic FASTA. Records are sorted by header; a duplicate header raises."""
    recs = stable_sorted(records)
    heads = [h for h, _ in recs]
    if len(set(heads)) != len(heads):
        counts = collections.Counter(heads)
        dup = stable_sorted(h for h, n in counts.items() if n > 1)
        raise SchemaError(f"{path}: duplicate FASTA headers: {dup[:5]}")
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        for head, seq in recs:
            fh.write(f">{head}\n")
            if wrap:
                for i in range(0, len(seq), wrap):
                    fh.write(seq[i : i + wrap] + "\n")
            else:
                fh.write(seq + "\n")
    assert_lf(path)
    return sha256_file(path)


def read_fasta(path: str | os.PathLike) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    head, buf = None, []
    for line in read_text_lf(path).split("\n"):
        if line.startswith(">"):
            if head is not None:
                recs.append((head, "".join(buf)))
            head, buf = line[1:], []
        elif line:
            buf.append(line)
    if head is not None:
        recs.append((head, "".join(buf)))
    return recs


# --------------------------------------------------------------------------------------
# Merge. No merge silently drops a row.
# --------------------------------------------------------------------------------------


def _keyset(df: pd.DataFrame, on: list[str]) -> set[tuple]:
    return set(map(tuple, df.loc[:, on].itertuples(index=False, name=None)))


def merge(
    left: pd.DataFrame,
    right: pd.DataFrame,
    on: str | Sequence[str],
    *,
    how: str = "inner",
    expect_left_unmatched: int | set,
    expect_right_unmatched: int | set,
    label: str = "",
    validate: str | None = None,
) -> pd.DataFrame:
    """Merge, printing both unmatched counts, raising unless each meets its declaration.

    `expect_*_unmatched` is an int (exact count) or a set of key tuples (exact set
    equality). Prefer the set: deleting one correct row and adding one wrong row leaves
    the count unchanged. There is no default; the caller must declare.
    """
    on = [on] if isinstance(on, str) else list(on)
    lk, rk = _keyset(left, on), _keyset(right, on)
    lu, ru = lk - rk, rk - lk

    tag = label or f"{how} on {on}"
    ldup = len(left) - len(lk)
    rdup = len(right) - len(rk)
    print(
        f"[merge] {tag}\n"
        f"    left : {len(left):>7} rows, {len(lk):>7} distinct keys"
        f"{f', {ldup} duplicate-key rows' if ldup else ''}\n"
        f"    right: {len(right):>7} rows, {len(rk):>7} distinct keys"
        f"{f', {rdup} duplicate-key rows' if rdup else ''}\n"
        f"    unmatched: left={len(lu)} right={len(ru)}"
    )
    for side, u in (("left", lu), ("right", ru)):
        if u:
            ex = ", ".join(repr(k[0] if len(k) == 1 else k) for k in stable_sorted(u)[:5])
            print(f"    {side}-only e.g.: {ex}{' ...' if len(u) > 5 else ''}")

    for side, got, want in (("left", lu, expect_left_unmatched), ("right", ru, expect_right_unmatched)):
        if isinstance(want, set):
            want_t = {k if isinstance(k, tuple) else (k,) for k in want}
            if got != want_t:
                raise MergeContractError(
                    f"{tag}: {side} unmatched set differs from declaration. "
                    f"unexpected={stable_sorted(got - want_t)[:10]} "
                    f"missing={stable_sorted(want_t - got)[:10]}"
                )
        elif len(got) != want:
            raise MergeContractError(
                f"{tag}: {side} unmatched = {len(got)}, declared {want}. "
                f"examples={stable_sorted(got)[:5]}"
            )

    try:
        out = left.merge(right, on=on, how=how, validate=validate)
    except pd.errors.MergeError as e:
        raise MergeContractError(f"{tag}: {e}") from e
    if validate == "1:1" and how == "inner" and len(out) != len(lk & rk):
        raise MergeContractError(f"{tag}: inner 1:1 produced {len(out)} rows, expected {len(lk & rk)}")
    print(f"    -> {len(out)} rows")
    return out


# --------------------------------------------------------------------------------------
# Checks. Register no check that has no input on which it fires.
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Check:
    name: str
    fn: Callable[[Any], None]
    fail_input: Any
    fail_message: str
    why: str


_CHECKS: dict[str, Check] = {}


def check(name: str, fn: Callable[[Any], None], known_fail_input: Any, why: str = "") -> Check:
    """Register an invariant, having first watched it go to FAIL.

    `fn(data)` raises CheckFailed when the property is violated. Registration *runs* it
    against `known_fail_input` and refuses the check unless it fires. Registration is therefore
    the record that this check discriminates, and a check that fires on nothing never registers.
    """
    if name in _CHECKS:
        raise VacuousCheck(f"check {name!r} registered twice")
    try:
        fn(known_fail_input)
    except CheckFailed as e:
        msg = str(e)
    except Exception as e:  # noqa: BLE001 - a check must fail *as a check*, not crash
        raise VacuousCheck(
            f"check {name!r} raised {type(e).__name__} on its known-FAIL input, not CheckFailed: {e}"
        ) from e
    else:
        raise VacuousCheck(
            f"check {name!r} did not fire on its known-FAIL input. It is vacuous: it would "
            f"report PASS on the defect it claims to detect."
        )
    c = Check(name, fn, known_fail_input, msg, why)
    _CHECKS[name] = c
    return c


def run_check(name: str, data: Any) -> None:
    _CHECKS[name].fn(data)


def registered_checks() -> list[Check]:
    return [_CHECKS[n] for n in stable_sorted(_CHECKS)]


def demonstrate_fail(stream=sys.stdout) -> int:
    """Run every registered check against its known-FAIL input and print the failure."""
    cs = registered_checks()
    print(f"{len(cs)} registered checks, each against the input it fires on:\n", file=stream)
    for c in cs:
        try:
            c.fn(c.fail_input)
        except CheckFailed as e:
            print(f"  FAIL  {c.name}\n       {e}", file=stream)
        else:
            raise VacuousCheck(f"{c.name} no longer fires on its known-FAIL input")
        if c.why:
            print(f"       ({c.why})", file=stream)
    return len(cs)


def require(cond: bool, msg: str) -> None:
    """The body of a check. Raises CheckFailed, which is what `check()` watches for."""
    if not cond:
        raise CheckFailed(msg)


def require_nonempty(s: Iterable, msg: str) -> None:
    """Assert that `s` holds at least one item, where an empty result means the step that made it
    examined or produced nothing. `msg` names that step. Never assert an exact count here."""
    xs = list(s)
    if not xs:
        raise CheckFailed(f"{msg}. The set is empty.")


# --------------------------------------------------------------------------------------
# Subprocesses. A dead subprocess is never reported as success.
# --------------------------------------------------------------------------------------


def run_cmd(cmd: Sequence[str], *, cwd: str | None = None, quiet: bool = False) -> str:
    if not quiet:
        print(f"[run] {' '.join(cmd)}")
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if p.returncode != 0:
        raise LactoError(
            f"{cmd[0]} exited {p.returncode}\n--- stdout ---\n{p.stdout}\n--- stderr ---\n{p.stderr}"
        )
    return p.stdout


# External-tool version pinning (a live tool version must not reach a deposited artefact).
_TOOL_VERSION_OK: set[str] = set()


def assert_tool_version(tool: str, version_argv: Sequence[str], version_re: str,
                        required: str, hint: str = "") -> None:
    """Refuse to run unless `tool` reports exactly `required`, probed at the point of use.

    run.sh pins no conda env, so an external tool resolves from PATH to whatever environment
    is active. A tool's output can depend on its version. If that output reaches a deposited
    artefact, two environments produce two artefacts from one frozen input, and a screen's
    verdict can silently flip. Fail loudly here rather than emit a different, un-reproducible
    artefact. Probed once per tool name (cached).
    """
    if tool in _TOOL_VERSION_OK:
        return
    p = subprocess.run(list(version_argv), capture_output=True, text=True)
    m = re.search(version_re, p.stdout + p.stderr)
    if not m:
        raise LactoError(
            f"could not read a {tool} version from `{' '.join(version_argv)}` "
            f"(output {(p.stdout + p.stderr)[:160]!r}); this build requires {tool} {required}."
        )
    if m.group(1) != required:
        msg = (
            f"{tool} {m.group(1)} is on PATH; this build requires exactly {tool} {required}. "
            f"A live tool version reaching a deposited artefact un-reproduces it. "
            f"Activate the build env: `conda activate lactotypedb`."
        )
        if hint:
            msg += f"\n  ({hint})"
        raise LactoError(msg)
    _TOOL_VERSION_OK.add(tool)


def provenance(module: Any) -> None:
    """Print the file the inspected module was actually imported from."""
    print(f"[provenance] {module.__name__} <- {module.__file__}")
