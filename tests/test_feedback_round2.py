"""Round-2 feedback verification (the 7 items from
DesignCheck_Claude_Code_Feedback_Round2.md). Logic items are tested directly;
UI items are asserted by presence in app.py (they render in Streamlit)."""

from pathlib import Path

from designcheck.analysis import analyze_pair, deviation_hotspots
from designcheck.examples import build_real_example
from designcheck.pdb_io import parse_pdb
from designcheck.report import build_markdown_report
from designcheck.verdict import PLDDT_THRESHOLDS, RMSD_PASS, decide

APP = (Path(__file__).resolve().parent.parent / "app.py").read_text()
REPORT = (Path(__file__).resolve().parent.parent / "designcheck" / "report.py").read_text()


def _report():
    d_txt, r_name, r_txt, _ = build_real_example()
    dchain = parse_pdb(d_txt, "d").longest_chain()
    rchain = parse_pdb(r_txt, r_name).longest_chain()
    res = analyze_pair(dchain, rchain, r_name, "ESMFold")
    return build_markdown_report("top7", "ESMFold", [res], deviation_hotspots([res]))


# Item 1 — non-structural failure caveat (report + app).
def test_item1_nonstructural_caveat():
    md = _report()
    assert "two-thirds" in md and "non-structural" in md
    assert "two-thirds" in APP and "non-structural" in APP


# Item 2 — thresholds surfaced with literature ranges + defaults + reused comment.
def test_item2_threshold_expander():
    assert "_threshold_expander" in APP
    assert "1.5" in APP and "70" in APP and "90" in APP          # literature ranges
    assert "not portable across" in APP                          # reused code comment


# Item 3 — adjustable scRMSD + pLDDT cutoffs actually change the verdict.
def test_item3_adjustable_thresholds():
    kw = dict(coverage=0.95, n_matched=100, plddt_available=True, plddt_mean=85, tm_score=0.8)
    assert decide(rmsd=1.8, **kw).label == "PASS"
    assert decide(rmsd=1.8, rmsd_pass=1.5, **kw).label == "CAUTION"   # stricter scRMSD
    kw2 = dict(coverage=0.95, n_matched=100, plddt_available=True, plddt_mean=75,
               tm_score=0.9, predictor="ESMFold", rmsd=1.0)
    assert decide(**kw2).label == "PASS"
    assert decide(plddt_cutoff=80, **kw2).label == "CAUTION"          # stricter pLDDT
    # defaults unchanged (backward compatible)
    assert RMSD_PASS == 2.0
    assert "Advanced settings" in APP and "scRMSD pass cutoff" in APP


# Item 4 — low coverage elevated into the verdict banner (single + best-of-N).
def test_item4_low_coverage_in_banner():
    assert APP.count("Low coverage:") >= 2   # render_single_pair and render_multi


# Item 5 — loading the real Top7 example auto-selects ESMFold.
def test_item5_example_autoselects_esmfold():
    assert 'st.session_state.dc_predictor = "ESMFold"' in APP
    assert 'key="dc_predictor"' in APP


# Item 6 — the truncating "Consensus hotspots" metric label is shortened.
def test_item6_hotspot_label_shortened():
    assert '("Consensus hotspots",' not in APP
    assert '("Hotspots",' in APP


# Item 7 — TM-like score clarified as an in-house approximation (report + app).
def test_item7_tmlike_caveat():
    md = _report()
    assert "simplified, in-house approximation" in md
    assert "simplified, in-house approximation" in APP


# Deferred items must NOT have been built.
def test_deferred_not_built():
    root = Path(__file__).resolve().parent.parent
    src = " ".join((root / "designcheck" / f).read_text()
                   for f in ("pdb_io.py", "analysis.py", "verdict.py"))
    assert "interface" not in src.lower()      # no interface/multimer QC
    assert "we do not parse PAE" in (root / "designcheck" / "pdb_io.py").read_text()
