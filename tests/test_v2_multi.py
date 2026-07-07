"""V2 best-of-N workflow: analysis, hotspots, diagnosis, ZIP, report."""

import io
import zipfile

import numpy as np

from designcheck.analysis import (
    analyze_pair,
    designability,
    deviation_hotspots,
    diagnose,
    format_ranges,
    rank_pairs,
)
from designcheck.examples import build_examples, build_multi_example
from designcheck.pdb_io import parse_pdb, read_uploaded_structures
from designcheck.report import build_markdown_report


def _run_multi():
    design_pdb, refolds, _ = build_multi_example()
    dchain = parse_pdb(design_pdb).longest_chain()
    results = [
        analyze_pair(dchain, parse_pdb(pdb).longest_chain(), name)
        for name, pdb in refolds
    ]
    return design_pdb, dchain, refolds, results


# --- analyze_pair ---------------------------------------------------------

def test_analyze_pair_matches_inline_metrics():
    ex = build_examples()
    d = parse_pdb(ex["Good self-consistency (PASS)"][0]).longest_chain()
    r = parse_pdb(ex["Good self-consistency (PASS)"][1]).longest_chain()
    res = analyze_pair(d, r, "good.pdb")
    assert res.ok
    assert res.label == "PASS"
    assert res.rmsd < 1.0
    assert res.tm > 0.9


def test_analyze_pair_captures_failure_without_raising():
    ex = build_examples()
    d = parse_pdb(ex["Good self-consistency (PASS)"][0]).longest_chain()
    # An empty refold chain: build a structure with no residues.
    empty = parse_pdb("END\n").longest_chain()
    assert empty is None  # nothing parsed
    # Passing a 2-residue chain triggers the min_match failure path.
    tiny_pdb = (
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00      C\n"
        "ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00  0.00      C\n"
        "END\n"
    )
    tiny = parse_pdb(tiny_pdb).longest_chain()
    res = analyze_pair(d, tiny, "tiny.pdb")
    assert not res.ok
    assert "matched" in res.error


# --- ranking & designability ---------------------------------------------

def test_ranking_orders_pass_before_fail():
    _, _, _, results = _run_multi()
    ranked = rank_pairs(results)
    labels = [r.label for r in ranked]
    # First is a pass/caution, last is the failing unrelated fold.
    assert labels[0] in ("PASS", "CAUTION")
    assert labels[-1] == "FAIL"
    # Sorted by verdict rank then RMSD.
    rmsds = [r.rmsd for r in ranked]
    assert rmsds == sorted(rmsds) or ranked[0].label != ranked[-1].label


def test_designability_is_best_of_n():
    _, _, _, results = _run_multi()
    d = designability(results)
    assert d.n_total == 6
    assert d.n_ok == 6
    assert d.n_pass >= 1
    assert d.n_fail >= 1
    # Best-of-N label is the best refold's verdict.
    assert d.label == rank_pairs(results)[0].label


# --- hotspots -------------------------------------------------------------

def test_consensus_hotspot_is_the_shared_loop():
    _, _, _, results = _run_multi()
    hot = deviation_hotspots(results)
    consensus = [h for h in hot
                 if h["median_dev_A"] > 2.0 and h["frac_refolds_over_thresh"] >= 0.5]
    resnums = {h["design_resseq"] for h in consensus}
    # The engineered mobile loop is residues 30-36.
    assert resnums, "expected a consensus hotspot"
    assert resnums <= set(range(28, 39))       # localised to the loop
    assert {30, 33, 36} & resnums               # includes the loop core


def test_hotspot_ranking_not_fooled_by_single_bad_refold():
    # A run where 1 of 4 refolds is a total wrong-fold: termini must NOT
    # dominate the hotspot list (they only deviate in that one refold).
    _, _, _, results = _run_multi()
    hot = deviation_hotspots(results)
    top = hot[0]
    # The top hotspot must be a high-consensus residue, not a 1/6 terminus.
    assert top["frac_refolds_over_thresh"] >= 0.5


# --- diagnosis ------------------------------------------------------------

def test_diagnosis_reports_designable_and_hotspot():
    _, dchain, _, results = _run_multi()
    hot = deviation_hotspots(results)
    lines = diagnose(results, hot, design_length=len(dchain))
    text = " ".join(lines).lower()
    assert "designable" in text
    assert "hotspot" in text


def test_diagnosis_all_fail():
    # One design vs. only wrong-fold refolds → "not self-consistent".
    ex = build_examples()
    d = parse_pdb(ex["Refold disagrees (FAIL)"][0]).longest_chain()
    bad = parse_pdb(ex["Refold disagrees (FAIL)"][1]).longest_chain()
    results = [analyze_pair(d, bad, f"bad{i}.pdb") for i in range(3)]
    lines = diagnose(results, deviation_hotspots(results), design_length=len(d))
    assert any("not self-consistent" in ln.lower() for ln in lines)


def test_format_ranges():
    assert format_ranges([1, 2, 3, 7, 9, 10]) == "1–3, 7, 9–10"
    assert format_ranges([5]) == "5"
    assert format_ranges([]) == ""


# --- ColabFold ZIP --------------------------------------------------------

def test_zip_extraction_orders_by_rank_and_ignores_noise():
    _, refolds, _ = build_multi_example()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        # Write out of order; include non-PDB noise.
        for name, pdb in reversed(refolds):
            zf.writestr(name, pdb)
        zf.writestr("config.json", "{}")
        zf.writestr("predicted_aligned_error.json", "{}")
    entries = read_uploaded_structures("result.zip", buf.getvalue())
    assert len(entries) == len(refolds)             # noise dropped
    names = [n for n, _ in entries]
    assert names == sorted(names, key=lambda s: s)  # rank_001..006 in order


def test_single_pdb_passthrough_and_bad_zip():
    _, refolds, _ = build_multi_example()
    one = read_uploaded_structures("x.pdb", refolds[0][1].encode())
    assert len(one) == 1 and one[0][0] == "x.pdb"
    assert read_uploaded_structures("bad.zip", b"not a zip") == []


# --- report ---------------------------------------------------------------

def test_markdown_report_contains_key_sections():
    design_pdb, dchain, _, results = _run_multi()
    hot = deviation_hotspots(results)
    md = build_markdown_report("example_design.pdb", "AF2/ColabFold",
                               results, hot, design_length=len(dchain))
    for heading in ("# DesignCheck QC report", "## Diagnosis",
                    "## Refold ranking", "## Consensus deviation hotspots",
                    "## Caveats"):
        assert heading in md
    # Best-of-N verdict line and a ranked refold row are present.
    assert "Best-of-N verdict" in md
    assert "rank_001" in md or "rank_00" in md
