"""DesignCheck — self-consistency QC for de novo protein design.

Two modes, one flow:
  * **Single pair** — one designed backbone vs. one refold (rich detail).
  * **Best-of-N** — one designed backbone vs. many refolds (ranking, consensus
    deviation hotspots, diagnosis, downloadable QC report, optional 3D overlay).

Run with:  streamlit run app.py
"""

from __future__ import annotations

from datetime import datetime, timezone

import html as _html

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from designcheck import __version__ as DC_VERSION
from designcheck.analysis import (
    NATURAL_SCRMSD,
    PairResult,
    analyze_pair,
    consensus_hotspots,
    designability,
    deviation_hotspots,
    diagnose,
    rank_pairs,
    terminal_resseqs,
)
from designcheck.examples import (
    build_examples,
    build_multi_example,
    build_real_example,
)
from designcheck.match import parse_residue_ranges
from designcheck.overlay import overlay_html, py3dmol_available, superposed_pdb
from designcheck.pdb_io import (
    Structure,
    dedupe_colabfold_models,
    parse_pdb,
    read_uploaded_structures,
)
from designcheck.report import build_markdown_report
from designcheck.ui_helpers import build_residue_table, table_to_csv
from designcheck.verdict import (
    COVERAGE_CAUTION,
    COVERAGE_PASS,
    PLDDT_THRESHOLDS,
    RMSD_FAIL,
    RMSD_PASS,
    TM_FAIL,
    TM_PASS,
)

st.set_page_config(page_title="DesignCheck", page_icon="🧬", layout="wide")


def _inject_global_css():
    """One professional CSS layer over the light theme — typography, refined
    metric cards, buttons, tabs, expanders, tables. Presentation only."""
    st.markdown(
        """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;500&display=swap');

:root { --dc-accent:#0d9488; --dc-teal:#14b8a6; --dc-bg:#ffffff;
        --dc-panel:#f8fafc; --dc-line:rgba(15,23,42,.10); --dc-muted:#64748b; }

/* Inter on text elements only — NOT bare spans/divs, so Streamlit's Material
   icon ligatures (expander arrows, upload icons, sidebar collapse) still render. */
.stApp, .stApp p, .stApp li, .stApp label, .stApp h1, .stApp h2, .stApp h3,
.stApp h4, .stApp h5, .stMarkdown, .stButton button, .stDownloadButton button,
input, textarea, [data-baseweb="select"] div {
    font-family:'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif !important;
}
/* preserve Streamlit's icon font (fixes icon names leaking as text) */
[data-testid="stIconMaterial"], span.material-icons, span.material-symbols-rounded {
    font-family:'Material Symbols Rounded', 'Material Icons' !important;
}
/* tighter, wider main column */
.block-container { padding-top:2.2rem; padding-bottom:3rem; max-width:1180px; }
h1,h2,h3,h4 { letter-spacing:-0.3px; font-weight:700; }
h2 { font-size:1.35rem; margin-top:.4rem; }
h3 { font-size:1.12rem; }
hr { border-color:var(--dc-line); }

/* refined metric cards */
div[data-testid="stMetric"] {
    background:linear-gradient(180deg, #ffffff, #f8fafc);
    border:1px solid var(--dc-line); border-radius:13px; padding:14px 16px;
    box-shadow:0 1px 2px rgba(15,23,42,.04);
    transition:border-color .15s ease, transform .15s ease, box-shadow .15s ease;
}
div[data-testid="stMetric"]:hover { border-color:rgba(13,148,136,.5);
    transform:translateY(-1px); box-shadow:0 4px 12px rgba(15,23,42,.06); }
div[data-testid="stMetricLabel"] p { color:var(--dc-muted); font-size:.74rem !important;
    font-weight:600; text-transform:uppercase; letter-spacing:.6px; }
div[data-testid="stMetricValue"] { font-weight:700; font-size:1.5rem; color:#0f172a;
    font-family:'JetBrains Mono', monospace !important; }

/* buttons */
.stButton>button, .stDownloadButton>button {
    border-radius:10px; border:1px solid var(--dc-line); font-weight:600;
    background:#ffffff; transition:all .15s ease;
}
.stButton>button:hover, .stDownloadButton>button:hover {
    border-color:var(--dc-accent); color:var(--dc-accent);
    box-shadow:0 0 0 3px rgba(13,148,136,.12);
}

/* expanders */
[data-testid="stExpander"] { border:1px solid var(--dc-line); border-radius:12px;
    background:#ffffff; overflow:hidden; }
[data-testid="stExpander"] summary { font-weight:600; }
[data-testid="stExpander"] summary:hover { color:var(--dc-accent); }

/* tabs — accent underline on active */
.stTabs [data-baseweb="tab-list"] { gap:6px; border-bottom:1px solid var(--dc-line); }
.stTabs [data-baseweb="tab"] { font-weight:600; color:var(--dc-muted);
    padding:8px 14px; }
.stTabs [aria-selected="true"] { color:#0f172a !important; }
.stTabs [data-baseweb="tab-highlight"] { background:var(--dc-accent) !important; height:2.5px; }

/* code block (copy verdict) */
.stCode, pre, code { font-family:'JetBrains Mono', monospace !important; border-radius:10px; }
[data-testid="stCode"] { border:1px solid var(--dc-line); border-radius:10px; }

/* dataframe rounding + sidebar edge */
[data-testid="stDataFrame"] { border:1px solid var(--dc-line); border-radius:12px; overflow:hidden; }
section[data-testid="stSidebar"] { border-right:1px solid var(--dc-line); }
section[data-testid="stSidebar"] .block-container { padding-top:1.6rem; }

/* sliders + inputs accent */
[data-testid="stSlider"] [role="slider"] { box-shadow:0 0 0 3px rgba(13,148,136,.18); }
/* thin accent bar at the very top of the page */
[data-testid="stAppViewContainer"]::before {
    content:""; position:fixed; top:0; left:0; right:0; height:3px; z-index:9999;
    background:linear-gradient(90deg, #38bdf8, #2dd4bf 55%, #38bdf8);
}
</style>
        """,
        unsafe_allow_html=True,
    )


_inject_global_css()

_BANNER = {"PASS": st.success, "CAUTION": st.warning,
           "FAIL": st.error, "INCONCLUSIVE": st.info}
_EMOJI = {"PASS": "✅", "CAUTION": "⚠️", "FAIL": "❌", "INCONCLUSIVE": "❔"}

# Verdict colours for the hero card (light theme). The vivid tones are used for
# the accent bar / badge / tint; the darker _VERDICT_TEXT tones are used for the
# label text so it has enough contrast on a white background. Presentation only.
_VERDICT_COLOR = {"PASS": "#14b8a6", "CAUTION": "#f59e0b",
                  "FAIL": "#f43f5e", "INCONCLUSIVE": "#94a3b8"}
_VERDICT_TEXT = {"PASS": "#0f766e", "CAUTION": "#b45309",
                 "FAIL": "#be123c", "INCONCLUSIVE": "#475569"}
_ACCENT = "#0d9488"          # deviation line (teal, readable on white)
_FAILZONE = "#ef4444"        # over-threshold band / rule


def _deviation_chart(resseqs, dev_values, threshold: float, y_title: str):
    """A styled deviation chart with a shaded 'fail zone' + dashed reference line
    at the scRMSD pass/fail threshold, so a viewer sees which peaks cross the
    line that matters. Presentation only — no computed number changes."""
    df = pd.DataFrame({"residue": list(resseqs), "dev": list(dev_values)})
    ymax = float(max(df["dev"].max(), threshold)) * 1.08 + 0.1
    band = (alt.Chart(pd.DataFrame({"y": [threshold], "y2": [ymax]}))
            .mark_rect(color=_FAILZONE, opacity=0.12)
            .encode(y=alt.Y("y:Q"), y2="y2:Q"))
    line = (alt.Chart(df).mark_line(color=_ACCENT, strokeWidth=2)
            .encode(x=alt.X("residue:Q", title="refold residue number"),
                    y=alt.Y("dev:Q", title=y_title, scale=alt.Scale(domain=[0, ymax])),
                    tooltip=["residue:Q", alt.Tooltip("dev:Q", format=".2f")]))
    rule = (alt.Chart(pd.DataFrame({"t": [threshold]}))
            .mark_rule(color=_FAILZONE, strokeDash=[6, 4], strokeWidth=1.5)
            .encode(y="t:Q"))
    label = (alt.Chart(pd.DataFrame({"t": [threshold],
                                     "txt": [f"{threshold:.1f} Å pass/fail"]}))
             .mark_text(align="left", dx=4, dy=-6, color=_FAILZONE, fontSize=11)
             .encode(y="t:Q", text="txt:N"))
    over = (alt.Chart(df[df["dev"] > threshold]).mark_circle(color=_FAILZONE, size=34)
            .encode(x="residue:Q", y="dev:Q",
                    tooltip=["residue:Q", alt.Tooltip("dev:Q", format=".2f")]))
    return (band + line + rule + label + over).properties(height=260)


def _verdict_hero(label: str, bullets, warnings=None, tag: str = ""):
    """The verdict card — the page's hero element. A custom card with a large
    icon + verdict word, a coloured accent bar, and clear separation from the
    reason bullets. Presentation only; the verdict itself is unchanged."""
    color = _VERDICT_COLOR.get(label, "#94a3b8")     # accent bar / badge / tint
    text = _VERDICT_TEXT.get(label, "#475569")       # darker label text for light bg
    emoji = _EMOJI.get(label, "❔")
    items = "".join(f"<li>{_html.escape(str(b))}</li>" for b in bullets)
    tag_html = (f'<span style="font-size:0.68rem;font-weight:700;letter-spacing:.6px;'
                f'color:{text};border:1px solid {color}88;border-radius:999px;'
                f'padding:2px 10px;margin-left:14px;vertical-align:middle;">{_html.escape(tag)}</span>'
                if tag else "")
    warn_html = ""
    for w in (warnings or []):
        warn_html += (f'<div style="margin-top:10px;padding:9px 13px;border-radius:9px;'
                      f'background:#fef2f2;border:1px solid {_FAILZONE}55;'
                      f'color:#b91c1c;font-size:0.88rem;">⚠️ {_html.escape(str(w))}</div>')
    st.markdown(
        f'<div style="border-left:7px solid {color};background:{color}14;'
        f'border:1px solid {color}33;border-left:7px solid {color};'
        f'border-radius:12px;padding:18px 22px;margin:4px 0 18px 0;">'
        f'<div style="font-size:1.75rem;font-weight:800;color:{text};line-height:1.15;">'
        f'{emoji}&nbsp;{label}{tag_html}</div>'
        f'<div style="height:1px;background:{color}44;margin:12px 0;"></div>'
        f'<ul style="margin:0;padding-left:1.15rem;color:#334155;font-size:0.93rem;'
        f'line-height:1.55;">{items}</ul>{warn_html}</div>',
        unsafe_allow_html=True,
    )


def _copy_verdict_line(label, rmsd, tm, coverage, plddt, extra=""):
    """Item 8: a one-line, plain-text summary in a code block (which carries a
    native hover 'copy' button) — ready to paste into Slack / email / a comment
    without a screenshot."""
    plddt_s = ("n/a" if plddt is None or (isinstance(plddt, float) and np.isnan(plddt))
               else f"{plddt:.1f}")
    line = (f"DesignCheck: {label} — scRMSD {rmsd:.2f} Å · TM-like {tm:.2f} · "
            f"coverage {coverage:.0%} · pLDDT {plddt_s}{extra}")
    st.caption("📋 Copy verdict (hover the box → copy icon):")
    st.code(line, language=None)


def _num(label, unit="Å", nd=2, help=None):
    fmt = f"%.{nd}f" + (f" {unit}" if unit else "")
    return st.column_config.NumberColumn(label, format=fmt, help=help)


_RANK_COLCONFIG = {
    "rank": st.column_config.NumberColumn("#", width="small"),
    "refold": st.column_config.TextColumn("Refold", width="small"),
    "verdict": st.column_config.TextColumn("Verdict", width="small"),
    "designable": st.column_config.TextColumn(
        "Designable", width="small",
        help="scRMSD < 2 Å and pLDDT > 70 (literature bar)."),
    "ca_rmsd_A": _num("Cα RMSD", help="Global RMSD after superposition."),
    "core_rmsd_A": _num("Core RMSD", help="Best 90% of residues, re-fit."),
    "term_trim_rmsd_A": _num("Term-trim RMSD",
                             help="Flexible chain ends dropped."),
    "tm_score": st.column_config.NumberColumn(
        "TM-like score", format="%.2f", help="> 0.5 = same fold."),
    "coverage": st.column_config.NumberColumn(
        "Coverage", format="percent", help="Matched / shorter chain."),
    "mean_pLDDT": st.column_config.NumberColumn(
        "Mean pLDDT", format="%.1f", help="Advisory only."),
    "motif_rmsd_A": _num("Motif RMSD", help="Motif-superposed; < 1 Å bar."),
}

_HOTSPOT_COLCONFIG = {
    "design_resseq": st.column_config.NumberColumn("Design res", width="small"),
    "residue": st.column_config.TextColumn("Type", width="small"),
    "region": st.column_config.TextColumn(
        "Region", width="small",
        help="Flexible chain terminus (often benign) vs internal (real signal)."),
    "n_refolds": st.column_config.NumberColumn("Refolds", width="small"),
    "median_dev_A": _num("Median dev"),
    "max_dev_A": _num("Max dev"),
    "frac_refolds_over_thresh": st.column_config.ProgressColumn(
        "Refolds > 2 Å", format="percent", min_value=0.0, max_value=1.0,
        help="Fraction of refolds where this residue exceeds 2 Å."),
}

_RESIDUE_COLCONFIG = {
    "design_resseq": st.column_config.NumberColumn("Design #", width="small"),
    "refold_resseq": st.column_config.NumberColumn("Refold #", width="small"),
    "residue": st.column_config.TextColumn("Res", width="small"),
    "ca_deviation_A": _num("Cα dev", nd=3),
    "ca_dev_over_2A": st.column_config.CheckboxColumn(
        "> 2 Å", help="Drives the global RMSD."),
    "refold_pLDDT": st.column_config.NumberColumn("pLDDT", format="%.1f"),
    "in_motif": st.column_config.CheckboxColumn("In motif"),
}


# --- helpers --------------------------------------------------------------

def _choose_chain(structure: Structure, label: str, key: str):
    """Chain selector; defaults to the longest chain (monomer-first)."""
    ids = structure.chain_ids
    if not ids:
        st.error(f"No protein Cα atoms found in the {label} file.")
        return None
    longest = structure.longest_chain()
    default_idx = ids.index(longest.chain_id) if longest else 0
    if len(ids) > 1:
        st.warning(
            f"{label} has {len(ids)} chains. DesignCheck is monomer-first — "
            f"defaulting to the longest chain (**{longest.chain_id}**, "
            f"{len(longest)} residues). Pick another below if needed."
        )
    labels = [f"{cid} ({len(structure.get(cid))} res)" for cid in ids]
    picked = st.selectbox(f"{label} chain", options=labels, index=default_idx, key=key)
    return structure.get(ids[labels.index(picked)])


def _card(col, label, value, help_text=None):
    col.metric(label, value, help=help_text)


def _metric_grid(cards, per_row=3):
    """Render (label, value, help) metric cards in rows of ``per_row``.

    Five metrics across a single row truncate their values (e.g. "34.73 Å" →
    "34…") on a 1280px window; wrapping to rows of 3 keeps every value fully
    readable. Trailing empty slots in the last row keep card widths aligned.
    """
    for i in range(0, len(cards), per_row):
        chunk = cards[i:i + per_row]
        cols = st.columns(per_row)
        for col, card in zip(cols, chunk):
            label, value, help_text = card
            col.metric(label, value, help=help_text)


def _now_utc() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def _caveats_expander():
    with st.expander("ℹ️ How to read this — metrics, caveats, and honest scope"):
        st.markdown(
            """
**Self-consistency, best-of-N.** *Designability* means: design ~8 sequences per
backbone and keep the **best** refold. Best-of-N mode does exactly that over the
refolds you provide, and reports the **designable rate** (fraction with
scRMSD < 2 Å and pLDDT > 70). A single bad refold does not condemn a backbone.
For reference, *natural* proteins refold at ~%.1f Å scRMSD.

**Geometry drives the verdict; pLDDT is advisory.** Confidence metrics are weak,
topology-dependent discriminators of success (ROC-AUC ≈ 0.66–0.73) — misfolded
designs can still score pLDDT > 82. A low pLDDT flags caution but never forces a
FAIL. If B-factors exceed 100 the file is treated as an experimental structure
and pLDDT is ignored.

**Global Cα RMSD is sensitive to flexible / terminal regions.** Read it with
**TM-like score** (> 0.5 = same fold), **core RMSD** (best 90%% of residues),
**terminus-trimmed RMSD** (drops the flexible chain ends), and the **hotspots**,
which are flagged as *terminus* (often benign) vs *internal* (a stronger signal).

**Motif RMSD** (optional) is superposed on the constrained site only; < 1 Å is
the usual motif-scaffolding bar. **Thresholds are not portable across
predictors** (single-sequence ESMFold vs MSA-based AF2/ColabFold).

**A Pass reflects structural self-consistency only.** A meaningful share of
real-world de novo design failures — roughly **two-thirds** in one published
2025 evaluation — are *non-structural* (poor expression, insolubility,
aggregation) and are **invisible** to this check. A Pass is not a guarantee the
design will work in the lab.

**The "TM-like score" is a simplified, in-house approximation** of TM-align's
approach — *not* the reference TM-align or US-align algorithm itself. Do not
treat it as directly comparable to a TM-score quoted in a published paper.
            """ % (NATURAL_SCRMSD,)
        )



def _threshold_expander(predictor: str):
    """Surface the verdict threshold heuristics (from verdict.py) so they are
    visible to the user, including the literature ranges and DesignCheck's
    defaults, plus any Advanced-settings override in effect."""
    adv_default, _low = PLDDT_THRESHOLDS.get(
        predictor, PLDDT_THRESHOLDS["AF2/ColabFold"])
    rmsd_bar = st.session_state.get("dc_rmsd_pass", RMSD_PASS)
    plddt_bar = st.session_state.get("dc_plddt_cutoff", adv_default)
    overridden = (rmsd_bar != RMSD_PASS) or (plddt_bar != adv_default)
    with st.expander("⚙️ Verdict thresholds used (heuristics)"):
        st.markdown(
            f"- **scRMSD pass:** ≤ **{rmsd_bar:.1f} Å** "
            f"(literature scRMSD conventions ≈ 1.5–2 Å; DesignCheck defaults to "
            f"{RMSD_PASS:.1f} Å). FAIL above {RMSD_FAIL:.1f} Å.\n"
            f"- **TM-like score:** ≥ **{TM_PASS:.2f}** same-fold bar "
            f"(FAIL below {TM_FAIL:.2f}).\n"
            f"- **Coverage pass:** ≥ **{COVERAGE_PASS:.0%}** "
            f"(comparison is untrustworthy below {COVERAGE_CAUTION:.0%}).\n"
            f"- **pLDDT advisory ({predictor}):** softens PASS→CAUTION below "
            f"**{plddt_bar:.0f}** (literature pLDDT conventions ≈ 70–90; advisory "
            "only — never forces a FAIL).\n\n"
            + ("_These values are **overridden** via Advanced settings._\n\n"
               if overridden else "")
            + "_These are **heuristics, not universal truth, and not portable "
            "across predictors** (single-sequence ESMFold vs MSA-based "
            "AF2/ColabFold) — adjust them in the sidebar's Advanced settings._"
        )


def _ranking_dataframe(results: list[PairResult]) -> pd.DataFrame:
    ranked = rank_pairs(results)
    has_motif = any(r.motif_selected and r.motif_n >= 3 for r in ranked)
    rows = []
    for i, r in enumerate(ranked, 1):
        row = {
            "rank": i,
            "refold": r.name,
            "verdict": f"{r.verdict.emoji} {r.label}",
            "designable": "✓" if r.is_designable else "",
            "ca_rmsd_A": round(r.rmsd, 2),
            "core_rmsd_A": round(r.core_rmsd, 2),
            "term_trim_rmsd_A": round(r.term_rmsd, 2),
            "tm_score": round(r.tm, 2),
            "coverage": round(r.coverage, 2),
            "mean_pLDDT": (None if np.isnan(r.mean_plddt) else round(r.mean_plddt, 1)),
        }
        if has_motif:
            row["motif_rmsd_A"] = (round(r.motif_val, 2) if r.motif_n >= 3 else None)
        rows.append(row)
    return pd.DataFrame(rows)


def _overlay_section(r: PairResult, key_prefix: str):
    """Download of superposed structures + optional in-app py3Dmol overlay."""
    st.markdown("**3D overlay** (design vs. refold, superposed)")
    pdb = superposed_pdb(r)
    st.download_button(
        "⬇️ Download superposed structures (PDB — chain A design, B refold)",
        data=pdb.encode("utf-8"),
        file_name=f"designcheck_{r.name}_superposed.pdb",
        mime="chemical/x-pdb",
        key=f"{key_prefix}superposed",
    )
    html = overlay_html(pdb)
    if html is not None:
        components.html(html, height=440)
        st.caption("Blue = design · orange = refold (Cα trace). Drag to rotate.")
    else:
        st.caption(
            "Install `py3Dmol` (`pip install py3Dmol`) for an in-app 3D overlay. "
            "The download above opens in PyMOL / ChimeraX / Mol* with no extra "
            "dependencies."
        )


# --- render: single pair --------------------------------------------------

def render_single_pair(r: PairResult, predictor: str, key_prefix: str = ""):
    if not r.ok:
        st.error(f"Could not analyse `{r.name}`: {r.error}")
        return

    v = r.verdict
    # Elevate a low-coverage warning into the verdict card itself (same
    # unmissable treatment as the low-designable-rate case in Best-of-N mode):
    # when coverage is low, the comparison spans only part of the structure and
    # the RMSD/TM numbers themselves should not be trusted.
    warnings = []
    if r.coverage < COVERAGE_PASS:
        strength = ("not trustworthy" if r.coverage < COVERAGE_CAUTION
                    else "of reduced reliability")
        warnings.append(
            f"Low coverage: {r.coverage:.0%} — the comparison spans only part of "
            f"the structure, so the RMSD / TM-like numbers above are {strength}. "
            "Weigh this result with caution regardless of the headline."
        )
    _verdict_hero(v.label, v.reasons, warnings)
    _copy_verdict_line(v.label, r.rmsd, r.tm, r.coverage,
                       r.plddt.mean if r.plddt.usable else None)
    _threshold_expander(predictor)

    st.markdown("**Geometry** (drives the verdict)")
    _metric_grid([
        ("Cα RMSD", f"{r.rmsd:.2f} Å",
         "Global RMSD over matched Cα after superposition. Pass bar ≈ 2 Å; "
         "sensitive to flexible loops/termini — compare with core RMSD."),
        ("TM-like score", f"{r.tm:.2f}",
         "Length-normalised fold similarity: the TM-score formula on the "
         "RMSD-optimal superposition (a lower bound on true TM-align, not "
         "scTM). > 0.5 = same fold; robust to outlier residues."),
        ("Core RMSD", f"{r.core.core_rmsd:.2f} Å",
         f"RMSD on the best {r.core.keep_fraction:.0%} of residues "
         f"({r.core.n_core}). A big drop from global RMSD ⇒ a few flexible "
         "residues, not a wrong fold."),
        ("Term-trim RMSD", f"{r.term_rmsd:.2f} Å",
         "RMSD after dropping the 3 flexible residues at each chain end — "
         "targets the terminal-flexibility confounder specifically."),
        ("Coverage", f"{r.coverage:.0%}",
         f"{r.n_matched} matched / shorter chain. "
         f"{r.core.frac_within_2A:.0%} of matched residues within 2 Å."),
    ])

    if r.motif_selected:
        st.markdown("**Motif / constrained site**")
        mcols = st.columns(3)
        if r.motif_n >= 3:
            _card(mcols[0], "Motif Cα RMSD", f"{r.motif_val:.2f} Å",
                  "Motif-superposed Cα RMSD. Motif-scaffolding success is usually "
                  "< 1 Å (RFdiffusion / MotifBench; this is Cα-only).")
            _card(mcols[1], "Motif residues", f"{r.motif_n}",
                  "Matched residues inside the motif selection.")
            if r.motif_val < 1.0:
                mcols[2].success("≤ 1 Å ✓")
            elif r.motif_val < 2.0:
                mcols[2].warning("1–2 Å")
            else:
                mcols[2].error("> 2 Å")
        else:
            st.info(f"Only {r.motif_n} motif residue(s) matched — need ≥ 3.")

    st.markdown("**Confidence** (advisory only — pLDDT is a weak discriminator)")
    _metric_grid([
        ("Mean pLDDT",
         f"{r.plddt.mean:.1f}" if r.plddt.usable else "n/a",
         "Mean refold B-factor (pLDDT). Does NOT drive the verdict."),
        ("Median pLDDT",
         f"{r.plddt.median:.1f}" if r.plddt.usable else "n/a",
         "Median refold B-factor (pLDDT)."),
    ])
    if r.plddt.note:
        st.caption("ℹ️ " + r.plddt.note)

    st.caption(
        f"Matching method: **{r.match.method}** · design {r.match.n_design} res · "
        f"refold {r.match.n_refold} res · matched-region sequence identity "
        f"{r.match.seq_identity:.0%}"
    )

    st.subheader("Per-residue Cα deviation")
    table = build_residue_table(r.match, r.sup, motif_mask=r.mmask,
                                plddt_rescaled=r.plddt.rescaled)
    _thr = float(st.session_state.get("dc_rmsd_pass", RMSD_PASS))
    st.altair_chart(
        _deviation_chart(table["refold_resseq"], r.sup.per_residue_dev, _thr,
                         "Cα deviation (Å)"),
        width="stretch",
    )
    st.caption(
        f"Deviation after global superposition; the dashed line marks the "
        f"{_thr:.1f} Å pass/fail threshold and points above it are highlighted. "
        "Localised spikes (loops/termini) often reflect mobility; broad "
        "elevation signals genuine disagreement."
    )

    st.subheader("Per-residue table")
    st.dataframe(table, width="stretch", height=300,
                 hide_index=True, column_config=_RESIDUE_COLCONFIG)
    st.download_button(
        "⬇️ Download residue table (CSV)",
        data=table_to_csv(table),
        file_name=f"designcheck_{r.name}_per_residue.csv",
        mime="text/csv",
        key=f"{key_prefix}res_csv",
    )

    _overlay_section(r, key_prefix)


# --- render: best-of-N ----------------------------------------------------

def render_multi(design_name, design_chain, results, predictor, motif_text):
    d = designability(results)
    hotspots = deviation_hotspots(results)
    term = terminal_resseqs(design_chain)
    diag = diagnose(results, hotspots, design_length=len(design_chain),
                    terminus_resseqs=term)
    con_hot = consensus_hotspots(hotspots)
    report_md = build_markdown_report(
        design_name, predictor, results, hotspots,
        motif_text=motif_text, design_length=len(design_chain),
        terminus_resseqs=term, generated_at=_now_utc(),
        rmsd_pass=st.session_state.get("dc_rmsd_pass"),
        plddt_cutoff=st.session_state.get("dc_plddt_cutoff"),
    )

    tabs = st.tabs(["📋 Summary", "📊 Ranking", "🔥 Hotspots",
                    "📝 QC report", "🔬 Inspect refold"])

    # --- Summary ---
    with tabs[0]:
        low_rate = d.n_ok and d.designable_rate < 0.5
        bullets = [
            f"{d.n_pass} pass · {d.n_caution} caution · {d.n_fail} fail — of "
            f"{d.n_ok} analysed refold(s)"
            + (f" ({d.n_total - d.n_ok} skipped)" if d.n_total > d.n_ok else "")
        ]
        warnings = []
        if low_rate:
            # Keep the headline from reading as agreement when only one refold
            # carries it: name the low rate right in the banner.
            warnings.append(
                f"Low designable rate: {d.designable_rate:.0%} "
                f"({d.n_designable}/{d.n_ok}). The verdict reflects only the "
                "single best refold — weigh it against the rate below, not as "
                "an all-clear."
            )
        # Elevate low coverage of the best refold into the banner too — the same
        # unmissable treatment as the low-designable-rate case above.
        if d.best and d.best.coverage < COVERAGE_PASS:
            strength = ("not trustworthy" if d.best.coverage < COVERAGE_CAUTION
                        else "of reduced reliability")
            warnings.append(
                f"Low coverage: {d.best.coverage:.0%} on the best refold — the "
                f"comparison spans only part of the structure, so its RMSD / "
                f"TM-like numbers are {strength}. Treat the verdict with caution."
            )
        _verdict_hero(d.label, bullets, warnings, tag="BEST-OF-N")
        if d.best:
            _copy_verdict_line(
                d.label, d.best.rmsd, d.best.tm, d.best.coverage,
                d.best.mean_plddt if not np.isnan(d.best.mean_plddt) else None,
                extra=f" · designable {d.designable_rate:.0%} ({d.n_designable}/{d.n_ok})")
        _threshold_expander(predictor)

        _metric_grid([
            ("Designable rate", f"{d.designable_rate:.0%}",
             f"{d.n_designable}/{d.n_ok} refolds meet scRMSD < 2 Å and "
             f"pLDDT > 70 (natural proteins ≈ {NATURAL_SCRMSD:.1f} Å)."),
            ("Best Cα RMSD",
             f"{d.best.rmsd:.2f} Å" if d.best else "n/a",
             f"Best refold: {d.best.name}" if d.best else ""),
            ("Best TM-like score",
             f"{d.best.tm:.2f}" if d.best else "n/a",
             "> 0.5 = same fold."),
            ("Refolds", f"{d.n_ok}",
             f"{d.n_total - d.n_ok} skipped." if d.n_total > d.n_ok else "All analysed."),
            ("Hotspots", f"{len(con_hot)}",
             "Consensus deviation hotspots: residues disagreeing in ≥ half the "
             "refolds (median > 2 Å). See the Hotspots tab for the full list."),
        ])
        st.caption(
            "**Verdict** reflects the *best* refold (best-of-N); the "
            "**designable rate** is the *fraction* of refolds meeting the "
            "scRMSD < 2 Å / pLDDT > 70 bar. A PASS with a low rate means one "
            "good sequence among several weaker ones."
        )

        st.subheader("Diagnosis")
        for line in diag:
            st.markdown(f"- {line}")

    # --- Ranking ---
    with tabs[1]:
        rank_df = _ranking_dataframe(results)
        # Surface the columns that justify a ranking (RMSD, TM-like) before the
        # long filename, which is truncated and not the useful part.
        order = ["rank", "verdict", "designable", "ca_rmsd_A", "tm_score",
                 "core_rmsd_A", "term_trim_rmsd_A", "coverage", "mean_pLDDT",
                 "refold"]
        if "motif_rmsd_A" in rank_df.columns:
            order.append("motif_rmsd_A")
        st.dataframe(rank_df, width="stretch", hide_index=True,
                     column_config=_RANK_COLCONFIG, column_order=order,
                     height=min(460, 70 + 35 * len(rank_df)))
        st.caption("↔ Scroll the table horizontally for core / terminus-trimmed "
                   "RMSD, coverage, pLDDT, and the refold filename.")
        skipped = [r for r in results if not r.ok]
        if skipped:
            with st.expander(f"{len(skipped)} file(s) skipped"):
                for r in skipped:
                    st.markdown(f"- `{r.name}` — {r.error}")
        st.download_button(
            "⬇️ Download ranking / all-refold summary (CSV)",
            data=table_to_csv(rank_df),
            file_name="designcheck_ranking.csv",
            mime="text/csv", key="rank_csv",
        )

    # --- Hotspots ---
    with tabs[2]:
        if hotspots:
            hs_df = pd.DataFrame(hotspots)
            hs_df["region"] = hs_df["design_resseq"].apply(
                lambda x: "terminus" if x in term else "internal")
            median_series = hs_df.set_index("design_resseq")["median_dev_A"].sort_index()
            _thr = float(st.session_state.get("dc_rmsd_pass", RMSD_PASS))
            st.altair_chart(
                _deviation_chart(median_series.index, median_series.values, _thr,
                                 "median deviation across refolds (Å)"),
                width="stretch")
            st.caption(
                f"Median Cα deviation per design residue across all refolds; the "
                f"dashed line marks the {_thr:.1f} Å threshold. Sustained peaks are "
                "consensus problem areas; a single wrong-fold refold is suppressed "
                "by the median.")
            show = hs_df[hs_df["frac_refolds_over_thresh"] >= 0.5][
                ["design_resseq", "residue", "region", "n_refolds",
                 "median_dev_A", "max_dev_A", "frac_refolds_over_thresh"]
            ].head(25)
            if len(show):
                st.dataframe(show, width="stretch", hide_index=True,
                             column_config=_HOTSPOT_COLCONFIG,
                             height=min(360, 60 + 30 * len(show)))
            else:
                st.caption("No residue exceeds 2 Å in ≥ half the refolds.")
        else:
            st.caption("No successful refolds to aggregate.")

    # --- QC report ---
    with tabs[3]:
        st.download_button(
            "⬇️ Download Markdown QC report",
            data=report_md.encode("utf-8"),
            file_name="designcheck_report.md",
            mime="text/markdown", key="report_md",
        )
        # Drop the report's own top-level "# DesignCheck QC report" H1 for the
        # in-app view (the tab already says "QC report"); the downloaded file
        # keeps it. This lifts the useful content above the fold.
        inapp_md = report_md
        if inapp_md.lstrip().startswith("# "):
            inapp_md = inapp_md.split("\n", 1)[1].lstrip("\n")
        st.markdown(inapp_md)

    # --- Inspect ---
    with tabs[4]:
        ok_names = [r.name for r in rank_pairs(results)]
        if ok_names:
            chosen = st.selectbox("Refold", ok_names, key="inspect")
            chosen_r = next(r for r in results if r.name == chosen)
            render_single_pair(chosen_r, predictor, key_prefix="inspect_")
        else:
            st.info("No analysable refold to inspect.")


def _render_hero():
    """Compact, product-style landing hero (light theme, teal accent). Short and
    sharp above the fold; the builder bio lives lower in _render_builder_note()."""
    st.markdown(
        '''
<div style="background:linear-gradient(180deg,#f0fdfa 0%,#ffffff 92%);
     border:1px solid rgba(13,148,136,.20);border-radius:22px;
     padding:40px 44px 32px;margin:6px 0 16px;text-align:center;">
  <div style="display:inline-flex;align-items:center;gap:8px;background:rgba(13,148,136,.10);
       color:#0f766e;border:1px solid rgba(13,148,136,.28);border-radius:999px;
       padding:5px 14px;font-size:.76rem;font-weight:700;letter-spacing:.4px;
       margin-bottom:18px;">🧬 DesignCheck</div>
  <div style="font-size:2.15rem;font-weight:800;letter-spacing:-.7px;line-height:1.3;
       color:#0f172a;max-width:760px;margin:0 auto;">
    Did your protein design refold into the structure you intended?</div>
  <p style="font-size:1.06rem;color:#475569;max-width:690px;margin:18px auto 0;line-height:1.6;">
    DesignCheck compares an intended backbone against its refolded prediction and reports
    <b>Cα RMSD</b>, <b>coverage</b>, <b>per-residue deviation</b>, and <b>pLDDT</b> —
    then gives you one clear <b>QC verdict</b>, before you commit real lab time.</p>
  <div style="margin-top:22px;display:flex;flex-wrap:wrap;justify-content:center;
       align-items:center;gap:8px;font-size:.85rem;font-weight:600;">
    <span style="background:#fff;border:1px solid rgba(15,23,42,.12);color:#475569;
      border-radius:8px;padding:5px 11px;">Backbone generation</span>
    <span style="color:#94a3b8;">→</span>
    <span style="background:#fff;border:1px solid rgba(15,23,42,.12);color:#475569;
      border-radius:8px;padding:5px 11px;">Sequence design</span>
    <span style="color:#94a3b8;">→</span>
    <span style="background:#fff;border:1px solid rgba(15,23,42,.12);color:#475569;
      border-radius:8px;padding:5px 11px;">Refold prediction</span>
    <span style="color:#0d9488;font-weight:800;">→</span>
    <span style="background:rgba(13,148,136,.12);border:1px solid rgba(13,148,136,.4);
      color:#0f766e;border-radius:8px;padding:5px 11px;font-weight:700;">DesignCheck QC</span>
  </div>
</div>
        ''',
        unsafe_allow_html=True,
    )
    # Three feature cards.
    _card = ('<div style="flex:1;min-width:210px;background:#fff;'
             'border:1px solid rgba(15,23,42,.10);border-radius:14px;padding:18px 18px;'
             'box-shadow:0 1px 2px rgba(15,23,42,.04);">'
             '<div style="font-size:1.25rem;">{icon}</div>'
             '<div style="font-weight:750;color:#0f172a;font-size:1.02rem;margin:6px 0 5px;">{title}</div>'
             '<div style="color:#64748b;font-size:.9rem;line-height:1.5;">{body}</div></div>')
    st.markdown(
        '<div style="display:flex;gap:16px;flex-wrap:wrap;margin:0 0 16px;">'
        + _card.format(icon="🔬", title="Compare",
                       body="Superpose the intended backbone on the refold and quantify "
                            "agreement — Cα RMSD, coverage, and per-residue deviation.")
        + _card.format(icon="📈", title="Diagnose",
                       body="See where and why they diverge — flexible termini vs. genuine "
                            "internal disagreement — on a per-residue deviation chart.")
        + _card.format(icon="✅", title="Decide",
                       body="Get one clear PASS / CAUTION / FAIL verdict — geometry-first, "
                            "pLDDT advisory — before you commit lab time.")
        + '</div>',
        unsafe_allow_html=True,
    )
    st.markdown(
        '<div style="text-align:center;font-weight:700;color:#0f766e;font-size:1.08rem;'
        'margin:2px 0 4px;">Run the demo or upload your own PDB pair below.'
        '<span style="font-size:1.3rem;vertical-align:-2px;margin-left:5px;">↓</span></div>',
        unsafe_allow_html=True,
    )


def _render_builder_note():
    """Small lower 'Built by Hasini De Silva' section (bio moved out of the hero)."""
    st.markdown(
        '''
<div style="border-top:1px solid rgba(15,23,42,.10);margin-top:16px;padding-top:18px;
     text-align:center;color:#64748b;font-size:.92rem;line-height:1.6;
     max-width:720px;margin-left:auto;margin-right:auto;">
  <div style="font-weight:750;color:#0f172a;font-size:1rem;margin-bottom:6px;">Built by Hasini De Silva</div>
  I'm Hasini De Silva, an AI-driven bioinformatician working across protein design, genomics,
  and drug discovery. This is the step I keep coming back to in my own work, so I built
  DesignCheck: a fast, honest way to check whether a design's refold actually matches
  what you meant to build.
</div>
        ''',
        unsafe_allow_html=True,
    )


# --- app body -------------------------------------------------------------

# Item 9: screenshot mode — one toggle that hides the sidebar and page chrome,
# leaving just the verdict card, metrics, and chart for a clean screenshot.
_tog_l, _tog_r = st.columns([5, 1])
with _tog_r:
    screenshot_mode = st.toggle(
        "📸", key="dc_screenshot",
        help="Screenshot mode: hide the sidebar and page chrome for a clean "
             "screenshot — just the verdict card, metrics, and chart. Toggle off "
             "to change inputs.")
if screenshot_mode:
    st.markdown(
        "<style>[data-testid='stSidebar'],[data-testid='collapsedControl']"
        "{display:none!important}</style>", unsafe_allow_html=True)
if not screenshot_mode:
    # Landing/hero at the very top; the existing tool renders unchanged below the divider.
    _render_hero()
    st.divider()
    st.markdown(
        '<div style="display:flex;align-items:center;gap:14px;margin:0 0 2px 0;">'
        '<div style="width:44px;height:44px;border-radius:12px;'
        'background:linear-gradient(135deg,#38bdf8,#2dd4bf);display:flex;'
        'align-items:center;justify-content:center;font-size:23px;'
        'box-shadow:0 4px 16px rgba(56,189,248,.35);">🧬</div>'
        '<div><div style="font-size:1.85rem;font-weight:800;letter-spacing:-.5px;'
        'line-height:1.25;padding-top:2px;color:#0f172a;">DesignCheck</div>'
        '<div style="font-size:.83rem;color:#64748b;margin-top:2px;">'
        'Self-consistency QC for de novo protein design</div></div></div>',
        unsafe_allow_html=True,
    )
    st.caption(
        "Compare a **designed backbone** against its refold for Cα RMSD, coverage, "
        "per-residue deviation, and pLDDT — with a clear QC verdict, a diagnosis of "
        "*why* a design diverges, and a downloadable report."
    )
    st.write("")

with st.sidebar:
    st.header("Input")

    single_examples = build_examples()
    # Item 7: short option labels that don't truncate in the sidebar; the fuller
    # description lives in the selectbox help tooltip and the caption below.
    EXAMPLE_REAL = "★ Top7 (real)"
    EXAMPLE_MULTI = "Best-of-N demo"
    example_names = (["— none —", EXAMPLE_REAL, EXAMPLE_MULTI]
                     + list(single_examples.keys()))
    example_choice = st.selectbox(
        "Load an example", example_names,
        help="★ Top7 (real) = published Top7 design (1QYS) vs an ESMFold refold. "
             "Best-of-N demo = synthetic 1 design → 6 refolds. The rest are "
             "synthetic single-pair controls.")
    st.caption("★ = real published design; the others are synthetic controls.")

    # Auto-select ESMFold when the bundled real Top7 example is loaded — its own
    # description states it is an ESMFold refold, so the dropdown should match.
    # Only fires on the load (example change), so a later manual choice sticks.
    if example_choice != st.session_state.get("dc_last_example"):
        st.session_state.dc_last_example = example_choice
        if example_choice == EXAMPLE_REAL:
            st.session_state.dc_predictor = "ESMFold"

    predictor = st.selectbox(
        "Refold predictor",
        ["AF2/ColabFold", "ESMFold"],
        key="dc_predictor",
        help="Sets advisory pLDDT thresholds. AF2/ColabFold uses MSAs and is "
             "more accurate; single-sequence ESMFold is arguably more honest for "
             "self-consistency. Thresholds are not portable across predictors.",
    )

    # Advanced settings: let a user override the verdict cutoffs. Defaults match
    # the built-in heuristics, so a user who ignores this changes nothing. This
    # answers the finding that pLDDT/scRMSD cutoffs are not standardised across
    # labs and studies. Values are wired into verdict.decide() as parameters.
    with st.expander("⚙️ Advanced settings"):
        st.caption("Verdict thresholds — sliders span the literature range; "
                   "defaults match the DesignCheck heuristics.")
        _plddt_default = float(PLDDT_THRESHOLDS.get(
            predictor, PLDDT_THRESHOLDS["AF2/ColabFold"])[0])
        # Item 6: sliders (bounded by the literature range) make the adjustable
        # range visually obvious, unlike cramped numeric steppers.
        rmsd_pass_override = st.slider(
            "scRMSD pass cutoff (Å)", min_value=1.5, max_value=2.0,
            value=float(min(max(RMSD_PASS, 1.5), 2.0)), step=0.05,
            help=f"Cα RMSD at/below which geometry passes. Literature scRMSD "
                 f"conventions ≈ 1.5–2 Å. DesignCheck default: {RMSD_PASS:.1f} Å.")
        plddt_cutoff_override = st.slider(
            f"pLDDT advisory cutoff ({predictor})", min_value=70.0, max_value=90.0,
            value=float(min(max(_plddt_default, 70.0), 90.0)), step=1.0,
            help=f"Mean pLDDT below which a geometric PASS softens to CAUTION "
                 f"(advisory only — never forces FAIL). Literature pLDDT "
                 f"conventions ≈ 70–90. Default for {predictor}: {_plddt_default:.0f}.")
    # expose the effective cutoffs to the threshold expander + report
    st.session_state.dc_rmsd_pass = rmsd_pass_override
    st.session_state.dc_plddt_cutoff = plddt_cutoff_override

    motif_text = st.text_input(
        "Motif / constrained-site residues (optional)",
        value="", placeholder="e.g. 10-25, 40, 55-60",
        help="Design residue numbers of a scaffolded functional site. Reports a "
             "motif-superposed Cα RMSD against the < 1 Å bar.",
    )

    st.markdown("**Or upload your own:**")
    design_file = st.file_uploader("Designed backbone (1 PDB)", type=["pdb", "ent"])
    refold_files = st.file_uploader(
        "Refolded prediction(s) — PDBs or a ColabFold ZIP",
        type=["pdb", "ent", "zip"], accept_multiple_files=True,
        help="One PDB for single-pair mode, or several PDBs / a ColabFold result "
             "ZIP for best-of-N. Relaxed/unrelaxed duplicates are de-duplicated.",
    )

    st.divider()
    st.caption(
        "Geometry drives the verdict; pLDDT is advisory. Read TM-like score, core & "
        "terminus-trimmed RMSD, and the hotspots — not just the global RMSD."
        + ("  \n\n✅ py3Dmol detected — 3D overlay available."
           if py3dmol_available() else
           "  \n\nℹ️ `pip install py3Dmol` to enable the in-app 3D overlay.")
    )
    st.caption(f"DesignCheck v{DC_VERSION} · self-consistency QC · "
               "pairwise, not a designability guarantee")


# --- resolve inputs -------------------------------------------------------

design_text = None
design_name = ""
refold_entries: list[tuple[str, str]] = []

if example_choice == EXAMPLE_REAL:
    d_txt, r_name, r_txt, desc = build_real_example()
    design_text, design_name = d_txt, "top7_1qys_design.pdb"
    refold_entries = [(r_name, r_txt)]
    st.info(f"**Example loaded:** {desc}")
elif example_choice == EXAMPLE_MULTI:
    d_txt, refolds, desc = build_multi_example()
    design_text, design_name = d_txt, "example_design.pdb"
    refold_entries = list(refolds)
    st.info(f"**Example loaded:** {desc}")
elif example_choice in single_examples:
    d_txt, r_txt, desc = single_examples[example_choice]
    design_text, design_name = d_txt, "example_design.pdb"
    refold_entries = [("example_refold.pdb", r_txt)]
    st.info(f"**Example loaded:** {desc}")
else:
    if design_file is not None:
        design_text = design_file.getvalue().decode("utf-8", errors="replace")
        design_name = design_file.name
    for f in (refold_files or []):
        refold_entries.extend(read_uploaded_structures(f.name, f.getvalue()))

# De-duplicate ColabFold relaxed/unrelaxed copies and report it.
refold_entries, dedup_notes = dedupe_colabfold_models(refold_entries)
for note in dedup_notes:
    st.info("ℹ️ " + note)

if not design_text or not refold_entries:
    st.info(
        "⬅️ **Get started:** load the **Best-of-N demo** from the sidebar to see "
        "the full report on synthetic data, or upload your own **designed "
        "backbone** (1 PDB) plus **one-or-more refolds** (individual PDBs or a "
        "ColabFold result ZIP)."
    )
    with st.expander("What DesignCheck does"):
        st.markdown(
            "- Superimposes the refold on your designed backbone and reports "
            "**Cα RMSD, coverage, core & terminus-trimmed RMSD**, and a "
            "**per-residue deviation** chart.\n"
            "- Reads **pLDDT** as an advisory confidence signal (geometry drives "
            "the verdict).\n"
            "- Explains **why** a design diverges (flexible termini vs. internal "
            "disagreement) and exports a **Markdown QC report**.\n"
            "- Also includes an in-house TM-like similarity approximation and a "
            "best-of-N mode for comparing several refolds of one backbone. Runs "
            "with no GPU and no external compute."
        )
    if not screenshot_mode:
        _render_builder_note()
    st.stop()


# --- parse design & select chain ------------------------------------------

design_struct = parse_pdb(design_text, design_name)
single_mode = len(refold_entries) == 1

name = text = refold_chain = None
if screenshot_mode:
    # Item 9: collapse the input controls to a one-line summary of what's loaded.
    design_chain = design_struct.longest_chain()
    if single_mode:
        name, text = refold_entries[0]
        refold_struct = parse_pdb(text, name)
        refold_chain = refold_struct.longest_chain()
        st.caption(
            f"📎 **{design_name}** (chain {design_chain.chain_id}) vs "
            f"**{name}** (chain {refold_chain.chain_id}) · predictor: {predictor}")
    else:
        st.caption(f"📎 **{design_name}** vs {len(refold_entries)} refolds · "
                   f"predictor: {predictor}")
    if design_chain is None or (single_mode and refold_chain is None):
        st.error("Could not resolve a chain for screenshot mode.")
        st.stop()
else:
    # Item 4: chain selectors side by side under one shared, smaller header, so the
    # verdict card is reachable with less scrolling (and fits a cleaner screenshot).
    st.markdown("##### Chains")
    if single_mode:
        name, text = refold_entries[0]
        refold_struct = parse_pdb(text, name)
        _dc, _rc = st.columns(2)
        with _dc:
            design_chain = _choose_chain(design_struct, "Design", key="design_chain")
        with _rc:
            refold_chain = _choose_chain(refold_struct, "Refold", key="refold_chain")
        if design_chain is None or refold_chain is None:
            st.stop()
    else:
        design_chain = _choose_chain(design_struct, "Design", key="design_chain")
        if design_chain is None:
            st.stop()

motif_resseqs = None
if motif_text.strip():
    try:
        motif_resseqs = parse_residue_ranges(motif_text)
    except ValueError:
        st.warning("Could not parse the motif spec. Use residue numbers and "
                   "ranges, e.g. `10-25, 40, 55-60`. Ignoring it for now.")
        motif_resseqs = None


# --- single-pair mode -----------------------------------------------------

if single_mode:
    st.divider()
    _rmsd_ovr = st.session_state.get("dc_rmsd_pass")
    _plddt_ovr = st.session_state.get("dc_plddt_cutoff")
    result = analyze_pair(design_chain, refold_chain, name, predictor,
                          motif_resseqs, rmsd_pass=_rmsd_ovr, plddt_cutoff=_plddt_ovr)
    render_single_pair(result, predictor)

    term = terminal_resseqs(design_chain)
    report_md = build_markdown_report(
        design_name, predictor, [result], deviation_hotspots([result]),
        motif_text=motif_text, design_length=len(design_chain),
        terminus_resseqs=term, generated_at=_now_utc(),
        rmsd_pass=_rmsd_ovr, plddt_cutoff=_plddt_ovr,
    )
    st.download_button(
        "⬇️ Download Markdown QC report", data=report_md.encode("utf-8"),
        file_name="designcheck_report.md", mime="text/markdown",
        key="single_report",
    )
    if not screenshot_mode:
        _caveats_expander()
        st.divider()
        st.caption("DesignCheck reports *pairwise* self-consistency for one "
                   "design/refold pair — not an experimental designability guarantee.")
        _render_builder_note()
    st.stop()


# --- best-of-N mode -------------------------------------------------------

st.caption(
    f"Best-of-N mode — monomer-first: the longest chain of each of "
    f"{len(refold_entries)} refold(s) is compared to the design."
)
st.divider()

results: list[PairResult] = []
with st.spinner(f"Analysing {len(refold_entries)} refold(s)…"):
    for name, text in refold_entries:
        rstruct = parse_pdb(text, name)
        rchain = rstruct.longest_chain()
        if rchain is None:
            results.append(PairResult(name, False,
                                      error="no protein Cα atoms found"))
            continue
        results.append(
            analyze_pair(design_chain, rchain, name, predictor, motif_resseqs,
                         rmsd_pass=st.session_state.get("dc_rmsd_pass"),
                         plddt_cutoff=st.session_state.get("dc_plddt_cutoff")))

render_multi(design_name, design_chain, results, predictor, motif_text)
if not screenshot_mode:
    _caveats_expander()
    st.divider()
    st.caption(
        "DesignCheck reports *pairwise* self-consistency, aggregated best-of-N over "
        "the refolds you provide. It is not an experimental designability guarantee."
    )
    _render_builder_note()
