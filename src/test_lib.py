#!/usr/bin/env python3
"""Every primitive in lib.py, shown FAILing on an input it must reject, and PASSing on
one it must accept.

A primitive that always raises is as useless as one that never does. Both directions are
asserted here, and a FAIL case that fails to fire is itself a failure of this suite
(an invariant that cannot fire reports PASS).

Run:  bash src/run.sh test
"""

from __future__ import annotations

import atexit
import contextlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emit  # noqa: E402
import lib  # noqa: E402

FAILURES: list[str] = []
N_FAIL = 0
N_PASS = 0


def _short(e: Exception, n: int = 110) -> str:
    s = " ".join(str(e).split())
    return s if len(s) <= n else s[: n - 3] + "..."


def expect_fail(label: str, exc: type[Exception], fn, /, *a, **k) -> None:
    """`fn` is required to raise `exc`. Not raising is a failure, because the check would report PASS.

    Parameters are positional-only: the callee under test may legitimately take its own
    `label`, `fn` or `exc` keyword, and the harness must not swallow it.
    """
    global N_FAIL
    try:
        fn(*a, **k)
    except exc as e:
        N_FAIL += 1
        print(f"  FAIL  {label}\n           {type(e).__name__}: {_short(e)}")
        return
    except Exception as e:  # noqa: BLE001
        FAILURES.append(f"{label}: raised {type(e).__name__}, expected {exc.__name__}: {e}")
        return
    FAILURES.append(f"{label}: DID NOT RAISE {exc.__name__}. Vacuous: it cannot detect its defect.")


def expect_pass(label: str, fn, /, *a, **k):
    global N_PASS
    try:
        v = fn(*a, **k)
    except Exception as e:  # noqa: BLE001
        FAILURES.append(f"{label}: raised {type(e).__name__}: {e}")
        return None
    N_PASS += 1
    print(f"  PASS  {label}")
    return v


def eq(label: str, got, want) -> None:
    global N_PASS
    if got != want:
        FAILURES.append(f"{label}: got {got!r}, want {want!r}")
        return
    N_PASS += 1
    print(f"  PASS  {label}")


@contextlib.contextmanager
def env(**kw):
    old = {k: os.environ.get(k) for k in kw}
    os.environ.update({k: v for k, v in kw.items() if v is not None})
    for k, v in kw.items():
        if v is None:
            os.environ.pop(k, None)
    try:
        yield
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def section(t: str) -> None:
    print(f"\n--- {t} " + "-" * max(0, 74 - len(t)))


def main() -> int:
    lib.provenance(lib)
    tmp = tempfile.mkdtemp(prefix="ltdb_testlib_")
    atexit.register(shutil.rmtree, tmp, True)

    # ------------------------------------------------------------------ environment
    section("assert_deterministic_env")
    with env(PYTHONHASHSEED="1", LC_ALL="C"):
        expect_fail("hash seed 1 refused", lib.EnvironmentError_, lib.assert_deterministic_env)
    with env(PYTHONHASHSEED="0", LC_ALL="en_AU.UTF-8"):
        expect_fail("non-C collation refused", lib.EnvironmentError_, lib.assert_deterministic_env)
    with env(PYTHONHASHSEED="0", LC_ALL="C"):
        expect_pass("seed 0 + LC_ALL=C accepted", lib.assert_deterministic_env)

    section("forbid_wallclock_columns")
    expect_fail("'generated_at' refused", lib.DeterminismError, lib.forbid_wallclock_columns, ["id", "generated_at"])
    expect_fail("'timestamp' refused", lib.DeterminismError, lib.forbid_wallclock_columns, ["timestamp"])
    # The pattern stays narrow, because these are legitimate NCBI data columns.
    expect_pass("'AsmReleaseDate_GenBank' allowed", lib.forbid_wallclock_columns, ["AsmReleaseDate_GenBank"])
    expect_pass("'SubmissionDate' allowed", lib.forbid_wallclock_columns, ["SubmissionDate"])

    # ------------------------------------------------------------------ identifiers
    section("norm_accession / accession_core")
    expect_fail("lost leading char 'CF_000014425.1'", lib.AccessionError, lib.norm_accession, "CF_000014425.1")
    expect_fail("no version 'GCF_000014425'", lib.AccessionError, lib.norm_accession, "GCF_000014425")
    expect_fail("non-numeric 'GCA_abc.1'", lib.AccessionError, lib.norm_accession, "GCA_abc.1")
    expect_fail("padded ' GCF_1.1'", lib.AccessionError, lib.norm_accession, " GCF_1.1")
    expect_fail("non-str 123", lib.AccessionError, lib.norm_accession, 123)
    eq("well-formed accepted", lib.norm_accession("GCF_000014425.1"), "GCF_000014425.1")
    eq(
        "GCA/GCF share a numeric core",
        lib.accession_core("GCA_000014425.1"),
        lib.accession_core("GCF_000014425.1"),
    )
    eq("distinct assemblies keep distinct cores",
       lib.accession_core("GCF_000014425.1") != lib.accession_core("GCF_000014445.1"), True)
    eq("is_accession is a predicate, not a repair", lib.is_accession("CF_1.1"), False)

    section("canon_pair")
    eq("(B,A) canonicalises to (A,B)", lib.canon_pair("B", "A"), ("A", "B"))
    eq("(A,B) is stable", lib.canon_pair("A", "B"), lib.canon_pair("B", "A"))

    section("enum_value (a four-valued field is not a boolean)")
    FROM_TYPE = {
        "": "non_type",
        "assembly from type material": "type",
        "assembly designated as neotype": "type",
        "assembly from heterotypic synonym type material": "heterotypic_synonym_type",
        "not used as type": "non_type",
    }
    expect_fail("unseen token raises", lib.EnumError, lib.enum_value, "assembly from paratype", FROM_TYPE, "FromType")
    eq("'assembly from type material' -> type", lib.enum_value("assembly from type material", FROM_TYPE, "f"), "type")
    eq("'not used as type' -> non_type", lib.enum_value("not used as type", FROM_TYPE, "f"), "non_type")
    eq(
        "heterotypic-synonym type is NOT 'type'",
        lib.enum_value("assembly from heterotypic synonym type material", FROM_TYPE, "f"),
        "heterotypic_synonym_type",
    )

    # ------------------------------------------------------------------ schema
    section("schema")
    expect_fail("duplicate columns", lib.SchemaError, lib.schema, "s_dup", ["a", "a"], ["a"])
    expect_fail("key not among columns", lib.SchemaError, lib.schema, "s_key", ["a", "b"], ["c"])
    expect_fail("wall-clock column", lib.DeterminismError, lib.schema, "s_wc", ["a", "created_at"], ["a"])
    S = expect_pass("declare schema before the data exists", lib.schema, "s_ok", ["id", "name", "n"], ["id"])
    expect_fail("declared twice", lib.SchemaError, lib.schema, "s_ok", ["id"], ["id"])

    # ------------------------------------------------------------------ write_table
    section("write_table")
    p = os.path.join(tmp, "t.csv")
    ok = pd.DataFrame({"id": ["b", "a"], "name": ["B", "A"], "n": ["2", "1"]})

    expect_fail("column set mismatch", lib.SchemaError, lib.write_table, ok.drop(columns=["n"]), p, S)
    expect_fail("extra column", lib.SchemaError, lib.write_table, ok.assign(zzz="x"), p, S)
    nan = ok.copy()
    nan.loc[0, "name"] = None
    expect_fail("NaN present", lib.SchemaError, lib.write_table, nan, p, S)
    flt = ok.copy()
    flt["n"] = [2.0, 1.0]
    expect_fail("unformatted float", lib.SchemaError, lib.write_table, flt, p, S)
    dup = pd.DataFrame({"id": ["a", "a"], "name": ["A", "A2"], "n": ["1", "2"]})
    expect_fail("non-unique key (ties break on input order)", lib.SchemaError, lib.write_table, dup, p, S)

    h1 = expect_pass("writes sorted, LF, no index", lib.write_table, ok, p, S)
    eq("header sorted by key", open(p, "rb").read(), b"id,name,n\na,A,1\nb,B,2\n")
    p2 = os.path.join(tmp, "t2.csv")
    h2 = lib.write_table(ok.iloc[::-1].reset_index(drop=True), p2, S)  # reversed input
    eq("row order of the input does not reach the artefact", h1, h2)

    pe = os.path.join(tmp, "empty.csv")
    lib.write_table(S.empty(), pe, S)
    eq("an EMPTY table still has its header", open(pe, "rb").read(), b"id,name,n\n")

    section("byte-identity across hash seeds")
    prog = (
        "import sys,os,pandas as pd;sys.path.insert(0,%r);import lib;"
        "S=lib.schema('x',['k'],['k']);"
        "s={'delta','alpha','charlie','bravo','echo'};"
        "print(lib.write_table(pd.DataFrame({'k':list(s)}),os.path.join(%r,'seed_'+os.environ['PYTHONHASHSEED']+'.csv'),S))"
        % (os.path.dirname(os.path.abspath(__file__)), tmp)
    )
    hashes = {}
    for seed in ("0", "1", "12345"):
        r = subprocess.run([sys.executable, "-c", prog], capture_output=True, text=True,
                           env={**os.environ, "PYTHONHASHSEED": seed, "LC_ALL": "C"})
        if r.returncode != 0:
            FAILURES.append(f"seed {seed} subprocess failed: {r.stderr}")
        hashes[seed] = r.stdout.strip()
    eq("write_table output identical across 3 hash seeds", len(set(hashes.values())), 1)
    # and the known-FAIL, where raw set iteration does not survive a seed change
    prog_bad = (
        "import os;s={'delta','alpha','charlie','bravo','echo'};print(','.join(s))"
    )
    raw = {}
    for seed in ("0", "1", "12345"):
        r = subprocess.run([sys.executable, "-c", prog_bad], capture_output=True, text=True,
                           env={**os.environ, "PYTHONHASHSEED": seed})
        raw[seed] = r.stdout.strip()
    eq("raw set iteration does vary across seeds (so the test above is not vacuous)",
       len(set(raw.values())) > 1, True)

    # ------------------------------------------------------------------ line endings
    section("read_text_lf / read_table")
    crlf = os.path.join(tmp, "crlf.csv")
    open(crlf, "wb").write(b"id,status\r\n1,correct name\r\n2,synonym\r\n")
    txt = expect_pass("CRLF folded to LF", lib.read_text_lf, crlf)
    eq("no CR survives ingest", "\r" in (txt or ""), False)
    df = lib.read_table(crlf)
    eq("last field carries no trailing CR", df["status"].tolist(), ["correct name", "synonym"])
    lone = os.path.join(tmp, "lonecr.csv")
    open(lone, "wb").write(b"id,status\n1,a\rb\n")
    expect_fail("lone CR refused", lib.LactoError, lib.read_text_lf, lone)
    natest = os.path.join(tmp, "na.csv")
    open(natest, "wb").write(b"acc,FromType\nGCF_1.1,\nGCF_2.1,NA\n")
    dfn = lib.read_table(natest)
    eq("'' stays '' and 'NA' stays 'NA' (never NaN)", dfn["FromType"].tolist(), ["", "NA"])

    # ------------------------------------------------------------------ staged genomes
    #
    # stage.py writes `<acc>.fna.gz`, and every reader of a staged assembly must take both forms. A
    # reader that takes `.fna` alone reports a staged genome as absent. These cases are the shape the
    # pipeline passes, a gzipped assembly beside an identical plain one.
    section("staged_genome_path / gzipped assemblies")
    gdir = os.path.join(tmp, "genomes")
    os.makedirs(gdir, exist_ok=True)
    fasta_bytes = b">contig_1 test\nACGTACGTAC\nGTNNGTACGT\n>contig_2 test\nTTTTACGTAA\n"
    open(os.path.join(gdir, "GCF_000000001.1.fna"), "wb").write(fasta_bytes)
    import gzip as _gzip
    with _gzip.open(os.path.join(gdir, "GCF_000000002.1.fna.gz"), "wb") as fh:
        fh.write(fasta_bytes)
    eq("a plain .fna is found",
       lib.staged_genome_path("GCF_000000001.1", gdir),
       os.path.join(gdir, "GCF_000000001.1.fna"))
    eq("a gzipped .fna.gz is found (this is what stage.py writes)",
       lib.staged_genome_path("GCF_000000002.1", gdir),
       os.path.join(gdir, "GCF_000000002.1.fna.gz"))
    eq("an unstaged accession resolves to None, not to a path that does not exist",
       lib.staged_genome_path("GCF_000000009.9", gdir), None)
    # Both files hold the same bytes, so the parsed records must be equal. Read through
    # expect_pass, not directly: without the decompression this raises UnicodeDecodeError on
    # gzip's second byte, and a bare call would abort the suite with a traceback instead of
    # reporting a named failure.
    gz_recs = expect_pass("read_fasta reads a gzipped assembly",
                          lib.read_fasta, os.path.join(gdir, "GCF_000000002.1.fna.gz"))
    eq("read_fasta gives the same records gzipped and plain",
       gz_recs, lib.read_fasta(os.path.join(gdir, "GCF_000000001.1.fna")))
    # Precedence, where both forms exist: .fna.gz wins, matching stage.py's own keymap order.
    open(os.path.join(gdir, "GCF_000000002.1.fna"), "wb").write(fasta_bytes)
    eq("with both present, .fna.gz wins (stage.py's order)",
       lib.staged_genome_path("GCF_000000002.1", gdir),
       os.path.join(gdir, "GCF_000000002.1.fna.gz"))
    # A file whose name says gzip and whose bytes do not: detection is on the bytes, so this
    # must parse as plain text rather than raise.
    open(os.path.join(gdir, "GCF_000000003.1.fna.gz"), "wb").write(fasta_bytes)
    eq("a mislabelled .gz that holds plain text still parses (magic bytes, not the name)",
       len(lib.read_fasta(os.path.join(gdir, "GCF_000000003.1.fna.gz"))), 2)

    # ------------------------------------------------------------------ check registry
    section("check() refuses a vacuous check")

    def always_true(_data) -> None:
        lib.require(True, "cannot fire")

    expect_fail("a check with no input on which it fires is REFUSED", lib.VacuousCheck,
        lib.check, "vacuous", always_true, {"anything"})

    def crashes(_data) -> None:
        raise ValueError("boom")

    expect_fail("a check that crashes (not CheckFailed) is REFUSED", lib.VacuousCheck,
        lib.check, "crashy", crashes, {"anything"})

    def no_heterotypic_in_type_set(data) -> None:
        bad = lib.stable_sorted(a for a, ft in data.items() if ft == "heterotypic_synonym_type")
        lib.require(not bad, f"heterotypic-synonym type material survived into the type set: {bad}")

    expect_pass("a check WITH a known-FAIL input registers", lib.check, "no_heterotypic_in_type_set",
          no_heterotypic_in_type_set, {"GCF_000179875.1": "heterotypic_synonym_type"},
          "the 19 heterotypic-enum assemblies must never be type genomes")
    expect_pass("...and passes on data where the defect is absent", lib.run_check,
          "no_heterotypic_in_type_set", {"GCF_000014425.1": "type"})
    expect_fail("...and goes to FAIL on data where it is present", lib.CheckFailed, lib.run_check,
        "no_heterotypic_in_type_set", {"GCF_000179875.1": "heterotypic_synonym_type"})

    section("require_nonempty: a zero from a set operation is a claim")
    expect_fail("empty removed-set refused", lib.CheckFailed, lib.require_nonempty, [], "heterotypic filter removed")
    expect_pass("non-empty removed-set accepted", lib.require_nonempty, ["Lactobacillus casei"], "removed")

    # ------------------------------------------------------------------ fasta + hashing
    section("write_fasta / sha256_seq")
    fa = os.path.join(tmp, "x.fasta")
    expect_fail("duplicate FASTA header", lib.SchemaError, lib.write_fasta, [("h", "AC"), ("h", "GT")], fa)
    expect_pass("deterministic FASTA", lib.write_fasta, [("b", "GG"), ("a", "AA")], fa)
    eq("records sorted by header", open(fa, "rb").read(), b">a\nAA\n>b\nGG\n")
    eq("round-trips", lib.read_fasta(fa), [("a", "AA"), ("b", "GG")])
    eq("sha256_seq ignores case and wrapping", lib.sha256_seq("ac gt\nAC"), lib.sha256_seq("ACGTAC"))
    eq("sha256_seq separates distinct sequences",
       lib.sha256_seq("ACGT") != lib.sha256_seq("ACGA"), True)

    section("run_cmd (a dead subprocess is never success)")
    expect_fail("non-zero exit raises", lib.LactoError, lib.run_cmd, ["false"], quiet=True)
    expect_pass("zero exit returns stdout", lib.run_cmd, ["true"], quiet=True)

    # ------------------------------------------------------------- release version centralised
    # One-definition guard: the release version must have exactly one definition, so a stray
    # hardcoded copy cannot silently disagree. Scan the shipping code files; the literal may
    # appear in version.py and nowhere else.
    section("the release version has exactly one definition")
    import glob
    import version as _ver
    _src = os.path.dirname(os.path.abspath(__file__))
    _repo = os.path.dirname(_src)
    # Code files of src/, validation/ and workflow/. The article's scripts (article_v1.1.0/) are kept as
    # they were and stand outside the scan.
    _code = ("*.py", "*.sh", "*.R")
    _shipping = sorted(
        [p for e in _code for p in glob.glob(os.path.join(_src, e))]
        + glob.glob(os.path.join(_repo, "validation", "*.py"))
        + [p for e in _code for d in ("", "*", "*/*")
           for p in glob.glob(os.path.join(_repo, "workflow", d, e))
           if "/outputs/" not in p])
    _holders = [os.path.relpath(p, _repo) for p in _shipping
                if _ver.VERSION in open(p, encoding="utf-8").read()]
    eq(f"the version literal {_ver.VERSION!r} appears in exactly one shipping code file",
       _holders, ["src/version.py"])
    # not vacuous: the same scan finds a token deliberately present in many files, so a second
    # hardcoded copy of the version is caught, so the check is capable of going to FAIL.
    _multi = [p for p in _shipping if "import lib" in open(p, encoding="utf-8").read()]
    eq("the scan sees a token present in >1 file, so the guard is not vacuous", len(_multi) > 1, True)
    eq("the scan reads workflow/ code", any("/workflow/pipeline/" in p for p in _shipping), True)
    section("each build has the right label and changelog baseline")
    _rel = _ver.RELEASES
    try:
        _ver.RELEASES = {"v1": "2026-01-01", "v2": "2026-01-01", "v3": "2026-06-01"}
        eq("the current release builds under its version", _ver.build_id("2026-06-01"), "v3")
        eq("the snapshot of an earlier release builds under its date", _ver.build_id("2026-01-01"), "2026-01-01")
        eq("a release diffs against the release before it, of an earlier snapshot",
           _ver.baseline_release("2026-06-01"), ("v2", "2026-01-01"))
        eq("an update diffs against the last release of an earlier snapshot",
           _ver.baseline_release("2026-03-01"), ("v2", "2026-01-01"))
        eq("a snapshot older than every release has no baseline", _ver.baseline_release("2025-12-01"), None)
        _ver.RELEASES = {"v1": "2026-01-01", "v2": "2026-01-01"}
        eq("a snapshot two releases share builds into the later one", _ver.build_id("2026-01-01"), "v2")
        eq("a release diffs against the release before it, of the same snapshot",
           _ver.baseline_release("2026-01-01"), ("v1", "2026-01-01"))
        _ver.RELEASES = {"v1": "2026-01-01"}
        eq("the first release has no baseline", _ver.baseline_release("2026-01-01"), None)
    finally:
        _ver.RELEASES = _rel
    eq("the current version is the last release", list(_rel)[-1], _ver.VERSION)
    eq("every earlier release is kept where version.py says",
       [v for v, p in _ver.EARLIER_RELEASE_ROOT.items() if not os.path.isfile(os.path.join(_repo, p, "lactotypedb.fasta"))], [])

    # .gitignore cannot import version.py, so its re-inclusion of the release folder is a copy, checked here.
    _gi = open(os.path.join(_repo, ".gitignore"), encoding="utf-8").read().splitlines()
    eq(f"the .gitignore re-includes {_ver.OUTPUT_ROOT}/", f"!{_ver.OUTPUT_ROOT}/" in _gi, True)

    # The family boundary decides the build's contamination quarantine and step 4's exclusion, so the
    # same scan requires one shipping code file to assign its value to a name. The scan must find
    # version.py's own assignment, so a pattern that matches nothing fails here as well.
    section("the family boundary has exactly one definition")
    _bdef = re.compile(rf"^\s*[A-Za-z_]\w*\s*=\s*{re.escape(repr(_ver.FAMILY_BOUNDARY))}\b", re.M)
    _bholders = [os.path.relpath(p, _repo) for p in _shipping
                 if _bdef.search(open(p, encoding="utf-8").read())]
    eq(f"the family boundary {_ver.FAMILY_BOUNDARY!r} is assigned in exactly one shipping code file",
       _bholders, ["src/version.py"])

    # The front page and the article folder tell a reader which data each release was built from.
    section("the front page gives each release the access date of its snapshot")
    import datetime as _dt
    _page = open(os.path.join(_repo, "README.md"), encoding="utf-8").read()
    _row = next((x for x in _page.splitlines() if x.startswith("| LPSN, NCBI and INSDC data accessed")), "")
    _dates = [f"{d.day} {d:%B %Y}" for d in (_dt.date.fromisoformat(x) for x in reversed(_rel.values()))]
    eq("README's access dates, current release first", re.findall(r"\d+ [A-Z][a-z]+ \d{4}", _row), _dates)
    _col = next((x for x in _page.splitlines() if x.startswith("| Release |")), "")
    eq("README's releases, current release first", re.findall(r"v\d+\.\d+\.\d+", _col), list(reversed(_rel)))

    section("the copy policy's two values have exactly one definition")
    for _n in ("MIN_16S_LEN", "LONGEST_COPY_FRACTION"):
        _d = re.compile(rf"^\s*{_n}\s*=\s*[\d.]+", re.M)
        eq(f"{_n} is assigned a number in exactly one file of src/",
           [os.path.relpath(p, _repo) for p in _shipping if p.startswith(_src + os.sep)
            and _d.search(open(p, encoding="utf-8").read())], ["src/version.py"])

    # ------------------------------------------------------ pinned tools agree everywhere
    # Every external tool whose output reaches a deposited artefact is pinned once in version.py
    # and checked at the point of use by whichever caller shells out to it. conda cannot import
    # that module, so each environment.yml necessarily carries its own copy. Assert the copies
    # equal the definition, so a pin bumped in one place and forgotten in another fails here
    # instead of silently building an environment the code then rejects at runtime.
    #
    # This covers every tool, not just vsearch: checking one and stopping lets another tool's pin
    # drift unnoticed across the copies.
    section("every pinned tool agrees across code and the conda specs")

    def _yml_pin(rel, tool):
        """The version a conda spec pins for `tool`, or None if it does not pin it.

        The trailing `#` comment is stripped before matching. Anchoring the version to
        end-of-line is weaker, because `- fastani=1.34   # ...` then fails to parse and returns
        None. The caller cannot tell that None from the None meaning "this spec does not pin the
        tool", so a real drift would be skipped rather than caught.
        """
        pat = re.compile(rf"^\s*-\s*{re.escape(tool)}\s*=\s*([0-9]+(?:\.[0-9]+)*)\s*$")
        for line in open(os.path.join(_repo, rel), encoding="utf-8"):
            line = line.split("#", 1)[0]          # drop any trailing comment
            m = pat.match(line)
            if m:
                return m.group(1)
        return None

    # Which specs exist to be cross-checked. Both ship, so both are always checked. The shape
    # stays conditional because a spec can be legitimately absent from a partial checkout.
    #
    # A conditional check rather than a silent skip. Two things keep it sound: the absent specs are
    # printed by name below, so the gap is named rather than inferred from a short list,
    # and the database spec is asserted present, so an empty set cannot make every loop below
    # vacuous and report PASS having compared nothing.
    _CANDIDATE_YMLS = ("environment.yml", "workflow/env/environment.yml")
    _YMLS = tuple(y for y in _CANDIDATE_YMLS if os.path.isfile(os.path.join(_repo, y)))
    _ABSENT = tuple(y for y in _CANDIDATE_YMLS if y not in _YMLS)
    print(f"  specs cross-checked:            {list(_YMLS)}")
    print(f"  specs ABSENT, not cross-checked: {list(_ABSENT) if _ABSENT else 'none'}")
    eq("the database spec is present, so this section compared something", "environment.yml" in _YMLS, True)

    # conda package name -> (the version.py constant it must equal, the specs that must pin it,
    # among those present). barrnap is the standing exception. The spec pins 1.10.6 and
    # the tool self-reports 1.10.5, so the code pin and the spec pin are legitimately different
    # values and comparing them would be wrong.
    _SPEC_EXPECT = {
        "vsearch": (_ver.VSEARCH_VERSION, _YMLS),
        "fastani": (_ver.FASTANI_VERSION, ("environment.yml",)),
    }
    for _tool, (_want, _specs) in _SPEC_EXPECT.items():
        for _yml in _specs:
            eq(f"{_yml} pins {_tool}=={_want}", _yml_pin(_yml, _tool), _want)

    # Point-of-use checks must assert the same constants. These are the values that actually gate
    # a run; a spec agreeing with itself while the code checks something else proves nothing.
    eq("emit checks the pinned vsearch", emit.VSEARCH[3], _ver.VSEARCH_VERSION)
    import ani as _ani  # noqa: E402
    import operons as _op  # noqa: E402
    eq("operons checks the pinned barrnap", _op.BARRNAP[3], _ver.BARRNAP_VERSION)
    eq("operons checks the pinned ribotyper", _op.RIBOTYPER[3], _ver.RIBOTYPER_VERSION)
    eq("ani checks the pinned fastANI", _ani.FASTANI_VERSION, _ver.FASTANI_VERSION)

    # Every pin carries a date and an upstream, so "has upstream moved since the pin was set?" is
    # answerable at all.
    for _tool, _meta in _ver.TOOL_PINS.items():
        eq(f"{_tool} pin records pinned_on", bool(_meta.get("pinned_on")), True)
        eq(f"{_tool} pin records upstream", str(_meta.get("upstream", "")).startswith("http"), True)
    # Ribovore is not a conda package, so it has no spec to cross-check. Assert that is declared,
    # rather than letting a silently-absent spec look like agreement.
    eq("ribotyper is declared as having no conda spec", _ver.TOOL_PINS["ribotyper"]["conda_spec"], False)
    # Length-agnostic: _YMLS is now whatever is present, so a literal [None, None] would fail on a
    # clone for having one spec rather than for a pin having drifted - the wrong reason, and one
    # that reads as a real regression.
    eq("the ribotyper pin is absent from every present spec, as declared",
       [_yml_pin(y, "ribovore") or _yml_pin(y, "ribotyper") for y in _YMLS], [None] * len(_YMLS))

    # not vacuous: the parser really reads the file, so a drifted pin is detectable rather than
    # unread. Feed it the shape a drifted spec would have and require it to come back different.
    import tempfile as _tf
    with _tf.NamedTemporaryFile("w", suffix=".yml", dir=_repo, delete=False) as _f:
        _f.write("dependencies:\n  - vsearch=0.0.1\n  - fastani=0.0.2\n")
        _drift = _f.name
    try:
        eq("the pin parser reads a drifted vsearch pin", _yml_pin(os.path.basename(_drift), "vsearch"), "0.0.1")
        eq("the pin parser reads a drifted fastani pin", _yml_pin(os.path.basename(_drift), "fastani"), "0.0.2")
        eq("the pin parser returns None for a tool the spec does not pin",
           _yml_pin(os.path.basename(_drift), "barrnap"), None)
    finally:
        os.unlink(_drift)

    # ------------------------------------------------------- the lock file agrees with the spec
    # lactotypedb.linux-64.lock is a fourth copy of every pinned version, after version.py, the
    # conda specs and the README. It is the copy most likely to drift unnoticed, because it is
    # regenerated by a tool rather than edited directly: `conda list --explicit` writes whatever
    # was installed at that moment, so a lock regenerated on a machine with the wrong vsearch
    # records the wrong vsearch and says nothing about it.
    section("the conda lock agrees with the pins it is supposed to freeze")

    def _lock_pin(text, tool):
        """The version the explicit lock records for `tool`, or None.

        Anchored on the leading '/' of the filename so `python` cannot match `ipython` and
        `datasets` cannot match `ncbi-datasets-cli`. Lines look like:
            https://conda.anaconda.org/conda-forge/linux-64/vsearch-2.31.0-h6a68c12_0.conda
        """
        m = re.search(rf"/{re.escape(tool)}-([0-9][^-]*)-", text)
        return m.group(1) if m else None

    _lockf = os.path.join(_repo, "lactotypedb.linux-64.lock")
    eq("the lock file ships with the repository", os.path.isfile(_lockf), True)
    _lock = open(_lockf, encoding="utf-8").read()

    # Where the code pin and the package name agree, the lock must equal version.py.
    for _tool, _want in (("vsearch", _ver.VSEARCH_VERSION), ("fastani", _ver.FASTANI_VERSION)):
        eq(f"lock records {_tool}=={_want}", _lock_pin(_lock, _tool), _want)

    # barrnap is the standing exception. The package is 1.10.6, the tool self-reports 1.10.5, and
    # version.py holds the self-report. So the lock is compared against environment.yml's package
    # pin, not against the code constant - comparing it to 1.10.5 would fail for the wrong reason.
    eq("lock and environment.yml agree on the barrnap PACKAGE",
       _lock_pin(_lock, "barrnap"), _yml_pin("environment.yml", "barrnap"))

    # Ribovore is not a conda package, so it must be absent from the lock. Assert that, rather
    # than letting a silently-absent entry look like agreement.
    eq("ribotyper/ribovore is absent from the lock, as declared",
       [_lock_pin(_lock, "ribovore"), _lock_pin(_lock, "ribotyper")], [None, None])

    # not vacuous, because the parser reads a drifted lock line and is not fooled by a
    # substring package name.
    _fake = ("https://conda.anaconda.org/conda-forge/linux-64/vsearch-0.0.1-h0_0.conda\n"
             "https://conda.anaconda.org/conda-forge/linux-64/ipython-9.9.9-h0_0.conda\n"
             "https://conda.anaconda.org/conda-forge/linux-64/ncbi-datasets-cli-1.2.3-h0_0.conda\n")
    eq("the lock parser reads a drifted version", _lock_pin(_fake, "vsearch"), "0.0.1")
    eq("the lock parser does not match a substring package name", _lock_pin(_fake, "python"), None)
    eq("the lock parser reports a tool the lock does not carry", _lock_pin(_fake, "barrnap"), None)

    # ------------------------------------------------- BUILDING.md's copy of the pins agrees
    # BUILDING.md states the pinned versions in prose, so a reader knows what to install. That is a
    # third copy of every constant, after version.py and the conda specs, and prose can drift from
    # the pins as easily as a spec can. BUILDING.md states that this cross-check exists, so it must.
    section("the versions BUILDING.md states agree with version.py")

    def _prose_versions(text, name):
        """Every version string the prose attaches to `name`, as a set.

        A set, not a first hit: a second, contradictory mention elsewhere in the file is exactly
        the drift this guards against, and first-match would read straight past it. Consistent
        repeats collapse to one element; an inconsistent one makes the set the wrong size and
        fails. An empty set means the prose never names the tool at all, which goes to FAIL rather
        than skipping the check, because the reader is then told to install something the README
        does not name.

        The separator is [\\s-]+ so the version inside the install URL (ribovore-1.0.5) is a
        checked copy too, rather than a fourth one drifting quietly behind a hyphen.
        """
        return set(re.findall(rf"{re.escape(name)}[\s-]+v?([0-9]+(?:\.[0-9]+)+)", text, re.I))

    _readme = open(os.path.join(_repo, "BUILDING.md"), encoding="utf-8").read()
    # pin key in TOOL_PINS -> the name that prose uses for that tool
    _PROSE_NAME = {"vsearch": "vsearch", "barrnap": "barrnap",
                   "ribotyper": "Ribovore", "fastani": "fastANI"}
    for _tool, _prose in _PROSE_NAME.items():
        eq(f"BUILDING.md states {_prose} at exactly the pinned {_tool} version",
           _prose_versions(_readme, _prose), {_ver.TOOL_PINS[_tool]["version"]})

    # not vacuous, because the parser sees a drifted prose version and reports a tool the prose
    # never names as absent rather than as agreeing.
    eq("the prose parser reads a drifted version",
       _prose_versions("install vsearch 2.30.1 now", "vsearch"), {"2.30.1"})
    eq("the prose parser catches two contradictory mentions",
       _prose_versions("vsearch 2.31.0 ... vsearch 2.30.1", "vsearch"), {"2.30.1", "2.31.0"})
    eq("the prose parser reports a tool the prose never names",
       _prose_versions("no tools mentioned here", "vsearch"), set())

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print(f"FAIL demonstrations: {N_FAIL}    PASS assertions: {N_PASS}")
    if FAILURES:
        print(f"\nFAILURES ({len(FAILURES)}):")
        for f in FAILURES:
            print(f"  ! {f}")
        return 1
    print("lib.py: every primitive observed FAILing on the defect it exists to catch,")
    print("        and PASSing on the input it must accept.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
