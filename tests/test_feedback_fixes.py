"""Regression tests for the DesignCheck feedback fixes (items 3–5).

Items 1 (metric-card wrapping) and 2 (ranking column order) are Streamlit layout
changes verified via the AppTest harness rather than unit tests; the substantive,
unit-testable pieces are covered here.
"""

import pathlib

from designcheck.analysis import analyze_pair, designability
from designcheck.examples import (
    build_examples,
    build_multi_example,
    build_real_example,
)
from designcheck.pdb_io import parse_pdb, summarise_plddt


# --- Item 5: a real, non-synthetic bundled example ------------------------

def test_real_example_data_files_exist():
    data = pathlib.Path(__file__).resolve().parents[1] / "designcheck" / "data"
    assert (data / "top7_1qys_design.pdb").exists()
    assert (data / "top7_esmfold_refold.pdb").exists()


def test_real_example_is_a_genuine_pass():
    design_pdb, refold_name, refold_pdb, desc = build_real_example()
    d = parse_pdb(design_pdb).longest_chain()
    r = parse_pdb(refold_pdb).longest_chain()
    # Real Top7 (1QYS) vs its ESMFold prediction: both chains present.
    assert len(d) > 80 and len(r) > 80
    res = analyze_pair(d, r, refold_name, predictor="ESMFold")
    assert res.ok
    assert res.label == "PASS"          # a real, designable case
    assert res.rmsd < 2.0
    assert res.tm > 0.5
    # ESMFold pLDDT arrives on a 0–1 scale and must be rescaled to 0–100.
    p = summarise_plddt(r.bfactors)
    assert p.usable and p.rescaled
    assert 50 < p.mean <= 100


def test_real_example_description_marks_it_real():
    _, _, _, desc = build_real_example()
    low = desc.lower()
    assert "real" in low and "1qys" in low
    assert "esmfold" in low


# --- Item 5 (cont.): synthetic examples are labelled synthetic ------------

def test_synthetic_examples_are_labelled_synthetic():
    for label, (_d, _r, desc) in build_examples().items():
        assert "synthetic" in desc.lower(), f"{label} not marked synthetic"


def test_multi_example_labelled_synthetic():
    _d, _refolds, desc = build_multi_example()
    assert "synthetic" in desc.lower()


# --- Item 3: low designable rate is the condition the banner keys on ------

def test_low_designable_rate_detected_for_multi_demo():
    design_pdb, refolds, _ = build_multi_example()
    d = parse_pdb(design_pdb).longest_chain()
    results = [analyze_pair(d, parse_pdb(p).longest_chain(), n) for n, p in refolds]
    dd = designability(results)
    # The demo is a PASS verdict with a deliberately low designable rate — the
    # exact "headline vs rate" mismatch the banner qualifier addresses.
    assert dd.label == "PASS"
    assert dd.designable_rate < 0.5
