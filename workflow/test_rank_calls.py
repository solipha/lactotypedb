"""Step 4 on small tables: the result names every species a variant fits, and a data set without Lactobacillaceae is a result.
Run by bash src/run.sh test."""
from __future__ import annotations

import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def step4(tmp_path, stage1, stage2, identity=None):
    """The rows of feature_rank_calls.tsv. stage1: name -> verdict. stage2: name -> the species it fits. identity: name ->
    the identity to the nearest type strain, of a variant that fits none and that step 3 kept."""
    s3 = tmp_path / "stage3"
    s3.mkdir()
    (tmp_path / "s1.tsv").write_text("feature\tverdict\n" + "".join(f"{f}\t{v}\n" for f, v in stage1.items()))
    (tmp_path / "s2.tsv").write_text("query_id\tcall\tcompatible_species\n" + "".join(f"{f}\tx\t{'|'.join(s)}\n" for f, s in stage2.items()))
    (tmp_path / "region.tsv").write_text("feat_id\tregion\n" + "".join(f"{f}\tV3-V4\n" for f in stage1))
    (s3 / "stage3_fate.tsv").write_text("feature\tfate\tidentity_to_type_strains\n"
                                        + "".join(f"{f}\tcandidate_clustered\t{v}\n" for f, v in (identity or {}).items()))
    (s3 / "stage3.provenance.tsv").write_text("stage\tstage3\n")
    (s3 / "fallback_all.matched.tsv").write_text("")
    (s3 / "fallback_screen_all.tsv").write_text("feature\tfallback_screen\tfallback_names\tabstaining_untested_at_region\n"
                                                + "".join(f"{f}\tno_match\t\t\n" for f in stage2))
    p = subprocess.run([sys.executable, os.path.join(HERE, "classify_features_by_rank.py"), "--stage1", str(tmp_path / "s1.tsv"),
                        "--stage2", str(tmp_path / "s2.tsv"), "--stage3", str(s3 / "stage3_fate.tsv"),
                        "--feat-region", str(tmp_path / "region.tsv"), "--out", str(tmp_path / "out")], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    with open(tmp_path / "out" / "feature_rank_calls.tsv", newline="") as fh:
        return p.stdout, list(csv.DictReader(fh, delimiter="\t"))


def test_the_result_names_every_species_a_variant_fits(tmp_path):
    three = ["Dellaglioa kimchii", "Dellaglioa algida", "Dellaglioa carnosa"]
    _, rows = step4(tmp_path, {"a": "in_family", "b": "in_family", "c": "out_of_family"}, {"a": three, "b": ["Lactobacillus iners"]})
    got = {r["feature"]: (r["outcome"], r["genus"], r["species"], r["n_compatible_species"], r["compatible_species"]) for r in rows}
    assert got == {"a": ("genus", "Dellaglioa", "", "3", "Dellaglioa algida;Dellaglioa carnosa;Dellaglioa kimchii"),
                   "b": ("species", "Lactobacillus", "Lactobacillus iners", "1", "Lactobacillus iners")}


def test_the_rank_of_a_variant_that_fits_no_species(tmp_path):
    # 98.65% (Kim et al. 2014), 94.5% and 86.5% (Yarza et al. 2014), each of them still in the lower rank
    want = {"98.65": "excluded_overshoot", "98.64": "undescribed_species", "94.5": "undescribed_species", "94.49": "undescribed_genus",
            "86.5": "undescribed_genus", "86.49": "excluded_not_family", "": "excluded_not_family"}
    names = {f"q{i}": v for i, v in enumerate(want)}
    _, rows = step4(tmp_path, dict.fromkeys(names, "in_family"), dict.fromkeys(names, []), names)
    assert {names[r["feature"]]: r["outcome"] for r in rows} == want


def test_a_data_set_without_the_family_is_a_result(tmp_path):
    said, rows = step4(tmp_path, {"a": "out_of_family", "b": "unplaced"}, {})
    assert rows == [] and "No sequence was placed in the Lactobacillaceae" in said
