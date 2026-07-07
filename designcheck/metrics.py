"""Superposition and self-consistency metrics (pure NumPy).

Cα RMSD after optimal rigid-body superposition (Kabsch algorithm), the
per-residue Cα deviation vector, a **TM-like score** (the TM-score formula
evaluated on the RMSD-optimal superposition — an approximation, not TM-align;
see ``tm_score``), a re-superposed "core" RMSD that is robust to a few flexible
residues, and an optional motif/constrained-site RMSD. These are the standard
self-consistency numbers used to judge whether a refold reproduces a designed
backbone.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Optimal rotation aligning P onto Q (both centred, same shape).

    Returns the rotation matrix R such that (P @ R) best matches Q in the
    least-squares sense. Includes the reflection correction so R is a proper
    rotation (det = +1).
    """
    # Orthogonal Procrustes: minimise ||P @ R - Q|| over rotations R.
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    return R


@dataclass
class SuperpositionResult:
    rmsd: float                       # Cα RMSD over matched atoms (Å)
    per_residue_dev: np.ndarray       # (N,) per-residue Cα deviation (Å)
    n_atoms: int
    design_aligned: np.ndarray        # design coords moved onto refold frame
    refold_ref: np.ndarray            # refold coords (centred back to original)


def superpose(design_ca: np.ndarray, refold_ca: np.ndarray) -> SuperpositionResult:
    """Superpose matched design Cα atoms onto refold Cα atoms.

    Convention: we move the *design* onto the *refold* so per-residue
    deviations are expressed in the refold's coordinate frame. RMSD is
    symmetric, so the direction does not affect the reported value.
    """
    if design_ca.shape != refold_ca.shape:
        raise ValueError(
            f"Coordinate sets differ in shape: {design_ca.shape} vs {refold_ca.shape}"
        )
    n = design_ca.shape[0]
    if n == 0:
        raise ValueError("No matched Cα atoms to superpose.")

    d_cen = design_ca.mean(axis=0)
    r_cen = refold_ca.mean(axis=0)
    P = design_ca - d_cen
    Q = refold_ca - r_cen

    R = kabsch(P, Q)
    P_rot = P @ R

    diff = P_rot - Q
    per_res = np.linalg.norm(diff, axis=1)
    rmsd = float(np.sqrt(np.mean(per_res ** 2)))

    return SuperpositionResult(
        rmsd=rmsd,
        per_residue_dev=per_res,
        n_atoms=n,
        design_aligned=P_rot + r_cen,
        refold_ref=refold_ca,
    )


def _rmsd_after_fit(a: np.ndarray, b: np.ndarray) -> tuple[float, np.ndarray]:
    """RMSD of a-onto-b after Kabsch fit; also returns per-point deviations."""
    P = a - a.mean(axis=0)
    Q = b - b.mean(axis=0)
    R = kabsch(P, Q)
    dev = np.linalg.norm(P @ R - Q, axis=1)
    return float(np.sqrt(np.mean(dev ** 2))), dev


def tm_d0(length: int) -> float:
    """TM-score length-normalisation distance d0(L) = 1.24·∛(L−15) − 1.8.

    Clamped to a 0.5 Å floor (and used directly for very short chains), matching
    the standard TM-align convention.
    """
    if length <= 21:
        return 0.5
    return max(1.24 * (length - 15) ** (1.0 / 3.0) - 1.8, 0.5)


def tm_score(per_residue_dev: np.ndarray, l_norm: int) -> float:
    """A **TM-like score** from matched-pair Cα deviations, normalised by ``l_norm``.

    TM = (1/L) · Σ_matched 1 / (1 + (d_i / d0(L))²).

    This is the genuine TM-score *formula*, but evaluated on the RMSD-optimal
    (Kabsch) superposition rather than the TM-score-maximising superposition that
    TM-align searches for — so it is a slight **lower bound** on true TM-align and
    is surfaced in the UI as "TM-like score", not "TM-score". ``l_norm`` should be
    the reference (intended/designed) chain length, so unmatched residues
    implicitly contribute 0 and low coverage lowers the score. The value > 0.5 is
    the conventional "same fold" boundary and is far less sensitive than RMSD to a
    few flexible/terminal outliers. (The function keeps the name ``tm_score`` for
    API stability.)
    """
    if l_norm <= 0 or per_residue_dev.size == 0:
        return 0.0
    d0 = tm_d0(l_norm)
    contributions = 1.0 / (1.0 + (per_residue_dev / d0) ** 2)
    return float(np.sum(contributions) / l_norm)


@dataclass
class CoreRMSDResult:
    core_rmsd: float          # RMSD after re-superposing on the retained core
    n_core: int               # residues retained
    keep_fraction: float      # fraction of matched residues retained
    frac_within_2A: float     # fraction of matched residues within 2 Å (global fit)


def core_rmsd(
    design_ca: np.ndarray,
    refold_ca: np.ndarray,
    global_dev: np.ndarray,
    keep_fraction: float = 0.9,
    min_core: int = 10,
) -> CoreRMSDResult:
    """Trimmed RMSD: drop the worst-deviating residues, then re-superpose.

    A high global RMSD driven by a few flexible loops/termini collapses here,
    while a genuinely wrong fold stays high — so the gap between global and core
    RMSD tells the user *why* the global number is what it is. Uses the global
    superposition only to rank residues; the core is then re-fit on its own.
    """
    n = design_ca.shape[0]
    frac_within_2A = float(np.mean(global_dev <= 2.0)) if n else 0.0

    if n < min_core:
        # Too small to trim meaningfully; report the global fit as the core.
        rmsd = float(np.sqrt(np.mean(global_dev ** 2))) if n else 0.0
        return CoreRMSDResult(rmsd, n, 1.0, frac_within_2A)

    keep = max(min_core, int(round(n * keep_fraction)))
    keep = min(keep, n)
    core_idx = np.argsort(global_dev)[:keep]
    rmsd, _ = _rmsd_after_fit(design_ca[core_idx], refold_ca[core_idx])
    return CoreRMSDResult(rmsd, keep, keep / n, frac_within_2A)


def terminus_trimmed_rmsd(
    design_ca: np.ndarray,
    refold_ca: np.ndarray,
    k: int = 3,
) -> tuple[float, int]:
    """RMSD after dropping the first and last ``k`` matched residues, re-fit.

    Chain termini are the most flexible part of a structure and routinely
    inflate global scRMSD even when the core is correct. Trimming them targets
    that specific confounder (complementing ``core_rmsd``, which trims the worst
    residues wherever they lie). Returns (rmsd, n_kept); if trimming would leave
    < 10 residues, returns the global RMSD unchanged.
    """
    n = design_ca.shape[0]
    if n - 2 * k < 10:
        rmsd, _ = _rmsd_after_fit(design_ca, refold_ca)
        return rmsd, n
    d = design_ca[k:n - k]
    r = refold_ca[k:n - k]
    rmsd, _ = _rmsd_after_fit(d, r)
    return rmsd, d.shape[0]


def motif_rmsd(
    design_ca: np.ndarray,
    refold_ca: np.ndarray,
    motif_mask: np.ndarray,
) -> tuple[float, int]:
    """Cα RMSD over motif residues, superposed on the motif itself.

    ``motif_mask`` is a boolean over the matched pairs. Motif RMSD is
    superposed on the motif (not the whole chain), matching how motif-scaffolding
    success is defined (RFdiffusion / MotifBench use a < 1 Å backbone cut-off).
    Returns (rmsd, n_motif); rmsd is NaN if fewer than 3 motif residues match.
    """
    idx = np.where(motif_mask)[0]
    if idx.size < 3:
        return float("nan"), int(idx.size)
    rmsd, _ = _rmsd_after_fit(design_ca[idx], refold_ca[idx])
    return rmsd, int(idx.size)
