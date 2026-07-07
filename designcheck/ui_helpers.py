"""Formatting helpers: the per-residue table and its CSV export."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .match import MatchResult
from .metrics import SuperpositionResult


def build_residue_table(
    match: MatchResult,
    sup: SuperpositionResult,
    motif_mask: np.ndarray | None = None,
    plddt_rescaled: bool = False,
) -> pd.DataFrame:
    """Per-residue table: numbering, residue type, Cα deviation, pLDDT, flags.

    pLDDT is taken from the refold's B-factor (that's the predictor output).
    ``plddt_rescaled`` must be the ``PLDDTSummary.rescaled`` flag from the SAME
    refold: when the headline "Mean pLDDT" rescaled a 0–1 scale to 0–100, the
    per-residue values here are rescaled by the identical ×100 factor, so the two
    numbers can never be on different scales for the same file.
    ``ca_dev_over_2A`` flags the residues that dominate the global RMSD so a user
    can see at a glance whether disagreement is localised. ``in_motif`` appears
    only when a motif selection is supplied.
    """
    factor = 100.0 if plddt_rescaled else 1.0
    rows = []
    for i, ((d, r), dev) in enumerate(zip(match.pairs, sup.per_residue_dev)):
        plddt = r.bfactor * factor
        row = {
            "design_resseq": d.resseq,
            "refold_resseq": r.resseq,
            "residue": d.one_letter,
            "ca_deviation_A": round(float(dev), 3),
            "ca_dev_over_2A": bool(dev > 2.0),
            "refold_pLDDT": (None if np.isnan(plddt) else round(float(plddt), 2)),
        }
        if motif_mask is not None:
            row["in_motif"] = bool(motif_mask[i])
        rows.append(row)
    return pd.DataFrame(rows)


def table_to_csv(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False).encode("utf-8")
