"""Verdict engine: pass / caution / fail / inconclusive.

**Geometry-first by design.** The verdict is driven by structural agreement —
Cα RMSD, a TM-like score, and matched coverage — following the field-standard
designability convention (scRMSD < 2 Å AND scTM > 0.5). pLDDT is treated as an
*advisory* signal only: research shows it is a weak, topology-dependent, and
frequently misleading discriminator of design success (misfolded designs can
still score pLDDT > 82; a large fraction of wrong predictions score ≥ 70). So a
low pLDDT can soften a geometric PASS to CAUTION, but it can **never** force a
FAIL on its own.

All thresholds are heuristics, not universal truth, and are not portable across
predictors (single-sequence ESMFold vs MSA-based AF2/ColabFold).
"""

from __future__ import annotations

from dataclasses import dataclass

# Predictor-aware pLDDT thresholds (mean pLDDT) — advisory only.
PLDDT_THRESHOLDS = {
    # predictor: (advisory_min, low_flag)
    "AF2/ColabFold": (80.0, 70.0),
    "ESMFold": (70.0, 60.0),
}

RMSD_PASS = 2.0
RMSD_FAIL = 4.0
TM_PASS = 0.5           # conventional "same fold" boundary
TM_FAIL = 0.45          # clearly not the same fold
COVERAGE_PASS = 0.80
COVERAGE_CAUTION = 0.50
MIN_MATCHED_ATOMS = 10


@dataclass
class Verdict:
    label: str          # "PASS" | "CAUTION" | "FAIL" | "INCONCLUSIVE"
    reasons: list[str]

    @property
    def emoji(self) -> str:
        return {
            "PASS": "✅",
            "CAUTION": "⚠️",
            "FAIL": "❌",
            "INCONCLUSIVE": "❔",
        }.get(self.label, "❔")


def decide(
    rmsd: float,
    coverage: float,
    n_matched: int,
    plddt_available: bool,
    plddt_mean: float,
    predictor: str = "AF2/ColabFold",
    seq_identity: float = 1.0,
    tm_score: float | None = None,
    rmsd_pass: float | None = None,
    plddt_cutoff: float | None = None,
) -> Verdict:
    """Combine metrics into a single verdict with human-readable reasons.

    ``rmsd_pass`` and ``plddt_cutoff`` optionally override the default scRMSD
    pass bar (``RMSD_PASS``) and the predictor's pLDDT advisory cutoff. Both
    default to ``None`` → the built-in heuristics, so behaviour is unchanged for
    any caller that does not set them. (pLDDT/scRMSD cutoffs are not standardised
    across labs and studies; this lets a user match their own convention.)

    Order of checks:
      1. Inconclusive gates (too few atoms, severe sequence mismatch).
      2. Geometric FAIL gates (RMSD / TM-like score / coverage) — pLDDT excluded.
      3. Geometric CAUTION gates.
      4. pLDDT advisory: can only downgrade a geometric PASS to CAUTION.
      5. Otherwise PASS.
    """
    reasons: list[str] = []
    rmsd_pass_bar = RMSD_PASS if rmsd_pass is None else rmsd_pass

    # 1. Inconclusive — we cannot make a trustworthy call.
    if n_matched < MIN_MATCHED_ATOMS:
        return Verdict(
            "INCONCLUSIVE",
            [f"Only {n_matched} matched Cα atoms — too few to judge reliably."],
        )
    if seq_identity < 0.5:
        return Verdict(
            "INCONCLUSIVE",
            [f"Matched-region sequence identity is {seq_identity:.0%}; the two "
             "structures may not be the same molecule."],
        )

    advisory_min, low_flag = PLDDT_THRESHOLDS.get(
        predictor, PLDDT_THRESHOLDS["AF2/ColabFold"]
    )
    if plddt_cutoff is not None:
        advisory_min = plddt_cutoff

    # 2. Geometric FAIL — hard structural disagreement. pLDDT is NOT a gate.
    fail = False
    if rmsd > RMSD_FAIL:
        fail = True
        reasons.append(f"Cα RMSD {rmsd:.2f} Å exceeds {RMSD_FAIL:.1f} Å.")
    if tm_score is not None and tm_score < TM_FAIL:
        fail = True
        reasons.append(
            f"TM-like score {tm_score:.2f} is below {TM_FAIL:.2f} — not the same fold."
        )
    if coverage < COVERAGE_CAUTION:
        fail = True
        reasons.append(f"Coverage {coverage:.0%} is below {COVERAGE_CAUTION:.0%}.")
    if fail:
        return Verdict("FAIL", reasons)

    # 3. Geometric CAUTION — moderate structural concern.
    caution = False
    if rmsd > rmsd_pass_bar:
        caution = True
        reasons.append(
            f"Cα RMSD {rmsd:.2f} Å is in the {rmsd_pass_bar:.1f}–{RMSD_FAIL:.1f} Å "
            "grey zone — check the per-residue plot and core RMSD to see whether "
            "a few flexible residues are responsible."
        )
    if tm_score is not None and tm_score < TM_PASS:
        caution = True
        reasons.append(
            f"TM-like score {tm_score:.2f} is below the {TM_PASS:.2f} same-fold bar."
        )
    if coverage < COVERAGE_PASS:
        caution = True
        reasons.append(
            f"Coverage {coverage:.0%} is below the {COVERAGE_PASS:.0%} pass bar."
        )

    # 4. pLDDT advisory — softens PASS→CAUTION only; never fails on its own.
    if plddt_available and plddt_mean < advisory_min:
        if not caution:
            caution = True
            reasons.append(
                f"Geometry passes, but mean pLDDT {plddt_mean:.1f} is only "
                f"confident-not-strong for {predictor} (< {advisory_min:.0f}). "
                "pLDDT is a weak discriminator — weigh it lightly."
            )
        else:
            reasons.append(
                f"Mean pLDDT {plddt_mean:.1f} is also below {advisory_min:.0f} "
                f"for {predictor} (advisory only)."
            )
        if plddt_mean < low_flag:
            reasons.append(
                f"pLDDT is notably low (< {low_flag:.0f}); the refold predictor "
                "had little confidence, though this alone does not condemn the "
                "design."
            )
    elif not plddt_available:
        reasons.append("No usable pLDDT — verdict is based on geometry only.")

    if caution:
        return Verdict("CAUTION", reasons)

    # 5. Pass.
    tm_txt = f", TM-like score {tm_score:.2f}" if tm_score is not None else ""
    reasons.append(
        f"Cα RMSD {rmsd:.2f} Å{tm_txt} over {coverage:.0%} coverage"
        + (f"; mean pLDDT {plddt_mean:.1f}." if plddt_available else ".")
    )
    return Verdict("PASS", reasons)
