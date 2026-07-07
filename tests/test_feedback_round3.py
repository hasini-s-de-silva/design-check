"""Round-3 feedback verification (the 10 items from
DesignCheck_Claude_Code_Feedback_Round3_UI.md): the pLDDT-scale bug fix plus
UI polish and small additions. Logic is tested directly; presentation items are
asserted by presence in app.py / config, since they render in Streamlit."""

from pathlib import Path

from designcheck.analysis import analyze_pair
from designcheck.examples import build_real_example
from designcheck.pdb_io import parse_pdb
from designcheck.ui_helpers import build_residue_table

ROOT = Path(__file__).resolve().parent.parent
APP = (ROOT / "app.py").read_text()


# Item 1 (the bug) — per-residue pLDDT uses the SAME rescale as the headline.
def test_item1_plddt_scale_agrees():
    d_txt, r_name, r_txt, _ = build_real_example()
    dchain = parse_pdb(d_txt, "d").longest_chain()
    rchain = parse_pdb(r_txt, r_name).longest_chain()
    res = analyze_pair(dchain, rchain, r_name, "ESMFold")
    assert res.plddt.rescaled is True                      # this example is 0–1 scale
    tbl = build_residue_table(res.match, res.sup, plddt_rescaled=res.plddt.rescaled)
    col = tbl["refold_pLDDT"].dropna()
    assert col.max() > 1.5                                 # rescaled to 0–100
    assert abs(col.mean() - res.plddt.mean) < 1.0          # agrees with headline
    # and the call site passes the rescale flag through
    assert "plddt_rescaled=r.plddt.rescaled" in APP


# Item 2 — a real theme in .streamlit/config.toml.
def test_item2_theme_config():
    cfg = (ROOT / ".streamlit" / "config.toml").read_text()
    for k in ("primaryColor", "backgroundColor", "secondaryBackgroundColor", "font"):
        assert k in cfg


# Item 3 — verdict rendered as a custom hero card (accent bar), not a plain box.
def test_item3_verdict_hero():
    assert "_verdict_hero" in APP
    assert "border-left" in APP                            # accent bar
    assert "_BANNER[v.label]" not in APP                   # old alert box gone


# Item 4 — two chain selectors side by side under one shared header.
def test_item4_columns_layout():
    assert "##### Chains" in APP
    assert "_dc, _rc = st.columns(2)" in APP


# Item 5 — deviation chart has a threshold reference line / shaded fail zone.
def test_item5_chart_threshold():
    assert "_deviation_chart" in APP
    assert "pass/fail" in APP and "mark_rule" in APP
    assert "st.altair_chart" in APP


# Item 6 — sliders (not numeric steppers) for the two thresholds.
def test_item6_sliders():
    assert 'st.slider(\n            "scRMSD pass cutoff' in APP
    assert "pLDDT advisory cutoff" in APP
    assert "st.number_input(" not in APP or "cutoff" not in APP.split("st.number_input(")[1][:60]


# Item 7 — shortened sidebar labels; fuller text moved to tooltip.
def test_item7_short_labels():
    assert 'EXAMPLE_MULTI = "Best-of-N demo"' in APP
    assert 'st.expander("⚙️ Advanced settings")' in APP    # no trailing "verdict thresholds"


# Item 8 — copy-verdict one-liner via a code block (native copy button).
def test_item8_copy_verdict():
    assert "_copy_verdict_line" in APP
    assert "DesignCheck:" in APP and "st.code(line" in APP


# Item 9 — screenshot-mode toggle that hides the sidebar/chrome.
def test_item9_screenshot_mode():
    assert 'key="dc_screenshot"' in APP
    assert "stSidebar" in APP and "display:none" in APP
    assert "if not screenshot_mode:" in APP


# Item 10 — advanced settings persist via session_state across entry points.
def test_item10_persistence_wired():
    assert "st.session_state.dc_rmsd_pass = rmsd_pass_override" in APP
    assert "st.session_state.dc_plddt_cutoff = plddt_cutoff_override" in APP


# Guardrail — verdict logic / ColabFold dedup / caveat text NOT changed.
def test_guardrails_untouched():
    # caveat text still present
    assert "two-thirds" in APP and "simplified, in-house approximation" in APP
    # verdict engine still geometry-first (unchanged core)
    vt = (ROOT / "designcheck" / "verdict.py").read_text()
    assert "pLDDT is treated as an" in vt and "advisory" in vt
    # ColabFold dedup untouched
    assert "dedupe_colabfold_models" in APP
