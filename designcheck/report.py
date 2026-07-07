"""Markdown QC report for a design vs. one-or-many refolds run.

Produces a self-contained, copy-pasteable report (GitHub-flavoured Markdown)
that records the verdict, the per-refold ranking, consensus hotspots, the
diagnosis, and the standing caveats — so a run can be dropped into a lab
notebook or a build-in-public post.
"""

from __future__ import annotations

from .analysis import (
    DESIGNABLE_PLDDT,
    DESIGNABLE_RMSD,
    NATURAL_SCRMSD,
    PairResult,
    consensus_hotspots,
    designability,
    diagnose,
    rank_pairs,
)
from .verdict import COVERAGE_PASS, RMSD_FAIL, RMSD_PASS, TM_PASS


def _fmt(x: float, unit: str = "", nd: int = 2) -> str:
    if x is None or x != x:  # NaN
        return "—"
    return f"{x:.{nd}f}{unit}"


def build_markdown_report(
    design_name: str,
    predictor: str,
    results: list[PairResult],
    hotspots: list[dict],
    *,
    motif_text: str = "",
    design_length: int | None = None,
    hotspot_threshold: float = 2.0,
    top_hotspots: int = 10,
    terminus_resseqs: set[int] | None = None,
    generated_at: str | None = None,
    rmsd_pass: float | None = None,
    plddt_cutoff: float | None = None,
) -> str:
    ranked = rank_pairs(results)
    d = designability(results)
    diag = diagnose(results, hotspots, hotspot_threshold, design_length,
                    terminus_resseqs)

    lines: list[str] = []
    lines.append("# DesignCheck QC report")
    lines.append("")
    lines.append(f"- **Designed backbone:** `{design_name}`"
                 + (f" ({design_length} residues)" if design_length else ""))
    lines.append(f"- **Refold predictor:** {predictor}")
    lines.append(f"- **Refolds analysed:** {d.n_ok} of {d.n_total}")
    if motif_text.strip():
        lines.append(f"- **Motif / constrained site:** `{motif_text.strip()}`")
    lines.append(f"- **Best-of-N verdict:** {_emoji(d.label)} **{d.label}**")
    lines.append(f"- **Designable rate:** {d.n_designable}/{d.n_ok} "
                 f"({d.designable_rate:.0%}) at scRMSD < {DESIGNABLE_RMSD:.0f} Å, "
                 f"pLDDT > {DESIGNABLE_PLDDT:.0f}")
    if generated_at:
        lines.append(f"- **Generated:** {generated_at}")
    lines.append("")

    # Diagnosis.
    lines.append("## Diagnosis")
    lines.append("")
    for item in diag:
        lines.append(f"- {item}")
    lines.append("")

    # Ranking table.
    lines.append("## Refold ranking (best first)")
    lines.append("")
    has_motif = any(r.motif_selected and r.motif_n >= 3 for r in ranked)
    header = ["#", "Refold", "Verdict", "Cα RMSD (Å)", "Core RMSD (Å)",
              "Term-trim RMSD (Å)", "TM-like score", "Coverage", "Mean pLDDT"]
    if has_motif:
        header.append("Motif RMSD (Å)")
    lines.append("| " + " | ".join(header) + " |")
    lines.append("|" + "---|" * len(header))
    for i, r in enumerate(ranked, 1):
        row = [
            str(i),
            f"`{r.name}`",
            f"{_emoji(r.label)} {r.label}",
            _fmt(r.rmsd),
            _fmt(r.core_rmsd),
            _fmt(r.term_rmsd),
            _fmt(r.tm),
            _fmt(r.coverage * 100, "%", 0),
            _fmt(r.mean_plddt, nd=1),
        ]
        if has_motif:
            row.append(_fmt(r.motif_val) if r.motif_n >= 3 else "—")
        lines.append("| " + " | ".join(row) + " |")

    # Skipped files.
    skipped = [r for r in results if not r.ok]
    if skipped:
        lines.append("")
        lines.append("### Skipped files")
        lines.append("")
        for r in skipped:
            lines.append(f"- `{r.name}` — {r.error}")
    lines.append("")

    # Hotspots.
    lines.append("## Consensus deviation hotspots")
    lines.append("")
    hot = consensus_hotspots(hotspots, hotspot_threshold)
    term = terminus_resseqs or set()
    if not hot:
        lines.append(f"No residue deviates by > {hotspot_threshold:.0f} Å in "
                     "≥ half of the refolds.")
    else:
        lines.append(f"Residues deviating > {hotspot_threshold:.0f} Å in ≥ half "
                     "the refolds (most consistent first). "
                     "**Region** flags whether a residue is at a flexible "
                     "chain terminus or internal:")
        lines.append("")
        lines.append("| Design res | Type | Region | Refolds | Median dev (Å) | Max dev (Å) | Frac over thresh |")
        lines.append("|---|---|---|---|---|---|---|")
        for h in hot[:top_hotspots]:
            region = "terminus" if h["design_resseq"] in term else "internal"
            lines.append(
                f"| {h['design_resseq']} | {h['residue']} | {region} | "
                f"{h['n_refolds']} | {h['median_dev_A']:.2f} | "
                f"{h['max_dev_A']:.2f} | {h['frac_refolds_over_thresh']:.0%} |"
            )
        if len(hot) > top_hotspots:
            lines.append("")
            lines.append(f"_…and {len(hot) - top_hotspots} more._")
    lines.append("")

    # Thresholds used.
    rmsd_bar = RMSD_PASS if rmsd_pass is None else rmsd_pass
    custom = rmsd_pass is not None or plddt_cutoff is not None
    lines.append("## Thresholds used")
    lines.append("")
    lines.append(f"- **Verdict (geometry-first):** PASS at RMSD ≤ {rmsd_bar:.1f} Å, "
                 f"TM-like ≥ {TM_PASS:.2f}, coverage ≥ {COVERAGE_PASS:.0%}; "
                 f"FAIL above {RMSD_FAIL:.1f} Å RMSD."
                 + (f" pLDDT advisory cutoff {plddt_cutoff:.0f}." if plddt_cutoff is not None else ""))
    if custom:
        lines.append("  - _Thresholds were overridden from the DesignCheck defaults "
                     f"(scRMSD pass defaults to {RMSD_PASS:.1f} Å) via Advanced settings._")
    lines.append("  - scRMSD conventions in the literature run ~1.5–2 Å and pLDDT "
                 "conventions ~70–90, depending on the study and predictor; these "
                 "are heuristics, not universal truth, and not portable across predictors.")
    lines.append(f"- **Designable rate:** scRMSD < {DESIGNABLE_RMSD:.0f} Å and "
                 f"pLDDT > {DESIGNABLE_PLDDT:.0f} (literature convention).")
    lines.append(f"- **Baseline:** natural proteins refold at ~{NATURAL_SCRMSD:.1f} Å scRMSD.")
    lines.append("")

    # Caveats.
    lines.append("## Caveats")
    lines.append("")
    lines.append(
        "- This is **pairwise self-consistency**, reported best-of-N across the "
        "refolds provided — not an experimental designability guarantee.")
    lines.append(
        "- **A Pass reflects structural self-consistency only.** A meaningful "
        "share of real-world de novo design failures — roughly two-thirds in one "
        "published 2025 evaluation — are non-structural (poor expression, "
        "insolubility, aggregation) and are invisible to this check. Do not read "
        "a Pass as a guarantee the design will work in the lab.")
    lines.append(
        "- The **\"TM-like score\" is a simplified, in-house approximation** of "
        "TM-align's approach, not the reference TM-align or US-align algorithm "
        "itself — do not treat it as directly comparable to a TM-score quoted in "
        "a published paper.")
    lines.append(
        "- **pLDDT is advisory only** (weak, topology-dependent discriminator; "
        "it never drives the verdict here).")
    lines.append(
        "- **Global Cα RMSD is sensitive to flexible/terminal regions** — read "
        "it with the TM-like score, core RMSD, terminus-trimmed RMSD, and hotspots.")
    lines.append(
        "- Thresholds are heuristics and are **not portable across predictors** "
        "(single-sequence ESMFold vs MSA-based AF2/ColabFold).")
    lines.append("")
    lines.append("_Generated by DesignCheck._")
    return "\n".join(lines) + "\n"


def _emoji(label: str) -> str:
    return {"PASS": "✅", "CAUTION": "⚠️", "FAIL": "❌",
            "INCONCLUSIVE": "❔"}.get(label, "❔")
