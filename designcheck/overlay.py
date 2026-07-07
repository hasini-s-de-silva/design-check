"""Structural overlay: a superposed PDB export (always) and an optional viewer.

The design is moved onto the refold's frame (the superposition already computed
for RMSD) and written as a two-chain Cα PDB — chain **A** = design, chain **B**
= refold — so it can be opened in PyMOL / ChimeraX / Mol* or rendered in-app.

The in-app 3D view uses ``py3Dmol`` **only if it is installed**; the app never
depends on it. The download always works with zero extra dependencies.
"""

from __future__ import annotations

import numpy as np

from .analysis import PairResult
from .pdb_io import THREE_TO_ONE

_ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items()}


def _ca_lines(coords: np.ndarray, resnames, chain: str, start_serial: int) -> list[str]:
    lines = []
    for i, (xyz, aa3) in enumerate(zip(coords, resnames)):
        serial = start_serial + i
        resnum = i + 1
        lines.append(
            f"ATOM  {serial:>5}  CA  {aa3:>3} {chain}{resnum:>4}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.0:6.2f}{0.0:6.2f}"
            f"           C"
        )
    return lines


def superposed_pdb(pair: PairResult) -> str:
    """Two-chain Cα PDB: chain A = superposed design, chain B = refold.

    Only the matched residues are written (those that entered the RMSD), in
    matched order, so the two traces correspond residue-for-residue.
    """
    if not pair.ok or pair.sup is None:
        return ""
    resnames = [_ONE_TO_THREE.get(d.one_letter, "ALA") for d, _ in pair.match.pairs]
    design = pair.sup.design_aligned          # design moved onto refold frame
    refold = pair.sup.refold_ref
    lines = ["REMARK  DesignCheck superposition: chain A = design, chain B = refold"]
    lines += _ca_lines(design, resnames, "A", 1)
    lines.append("TER")
    lines += _ca_lines(refold, resnames, "B", len(resnames) + 2)
    lines.append("TER")
    lines.append("END")
    return "\n".join(lines) + "\n"


def py3dmol_available() -> bool:
    try:
        import py3Dmol  # noqa: F401
        return True
    except Exception:
        return False


def overlay_html(pdb_text: str, height: int = 420) -> str | None:
    """Self-contained HTML for a py3Dmol overlay, or None if py3Dmol is absent.

    Chain A (design) is drawn in blue, chain B (refold) in orange, as Cα traces.
    """
    if not py3dmol_available():
        return None
    import py3Dmol

    view = py3Dmol.view(width="100%", height=height)
    view.addModel(pdb_text, "pdb")
    view.setStyle({"chain": "A"}, {"cartoon": {"color": "#3b6fd6"},
                                   "line": {"color": "#3b6fd6"}})
    view.setStyle({"chain": "B"}, {"cartoon": {"color": "#e07b39"},
                                   "line": {"color": "#e07b39"}})
    # Cα-only structures have no cartoon; show the trace as spheres+lines too.
    view.addStyle({"chain": "A"}, {"sphere": {"radius": 0.35, "color": "#3b6fd6"}})
    view.addStyle({"chain": "B"}, {"sphere": {"radius": 0.35, "color": "#e07b39"}})
    view.zoomTo()
    return view._make_html()
