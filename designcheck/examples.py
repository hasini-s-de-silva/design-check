"""Bundled synthetic demo pairs (deterministic, no external files needed).

We build an ideal α-helix Cα backbone as the "designed" structure, then derive
three "refold" variants that exercise each verdict:

* good     — near-identical refold with small noise + high pLDDT  → PASS
* caution  — one terminus displaced + moderate pLDDT             → CAUTION
* mismatch — an unrelated extended fold + low pLDDT              → FAIL

Coordinates are Cα-only, which is all DesignCheck compares. pLDDT is written
into the B-factor column of the refold; the design is emitted as a bare
backbone (B-factor 0) to demonstrate defensive "pLDDT unavailable" handling.
"""

from __future__ import annotations

import numpy as np

# A fixed pseudo-sequence so both members of a pair share residue identities.
_SEQ = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ")


def _ideal_helix(n: int) -> np.ndarray:
    """Ideal α-helix Cα trace: ~1.5 Å rise, ~100° turn, ~2.3 Å radius."""
    radius = 2.3
    rise = 1.5
    turn = np.deg2rad(100.0)
    idx = np.arange(n)
    ang = idx * turn
    x = radius * np.cos(ang)
    y = radius * np.sin(ang)
    z = idx * rise
    return np.column_stack([x, y, z])


def _extended(n: int) -> np.ndarray:
    """Extended β-like Cα trace: ~3.5 Å rise, near-linear (an unrelated fold)."""
    rise = 3.5
    idx = np.arange(n)
    x = 0.4 * np.sin(idx * 0.6)
    y = 0.4 * np.cos(idx * 0.6)
    z = idx * rise
    return np.column_stack([x, y, z])


def _ca_pdb(coords: np.ndarray, seq: str, bfactors, chain: str = "A") -> str:
    """Write a Cα-only PDB string."""
    from .pdb_io import THREE_TO_ONE

    one_to_three = {v: k for k, v in THREE_TO_ONE.items()}
    lines = []
    for i, (xyz, aa) in enumerate(zip(coords, seq), start=1):
        resname = one_to_three.get(aa, "ALA")
        b = float(bfactors[i - 1])
        # Fixed-width PDB columns: serial(7-11), " CA "(13-16), resname(18-20),
        # chain(22), resSeq(23-26), x/y/z(31-54), occ(55-60), tempFactor(61-66).
        lines.append(
            f"ATOM  {i:>5}  CA  {resname:>3} {chain}{i:>4}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.0:6.2f}{b:6.2f}"
            f"           C"
        )
    lines.append("TER")
    lines.append("END")
    return "\n".join(lines) + "\n"


def _rng(seed: int) -> np.random.Generator:
    return np.random.default_rng(seed)


def build_examples() -> dict:
    """Return {label: (design_pdb_text, refold_pdb_text, description)}."""
    n = 60
    seq = _SEQ[:n]
    base = _ideal_helix(n)
    zero_b = np.zeros(n)

    design_pdb = _ca_pdb(base, seq, zero_b)

    # good: small isotropic noise, high pLDDT
    g = _rng(1)
    good_coords = base + g.normal(scale=0.35, size=base.shape)
    good_b = np.clip(g.normal(loc=91, scale=3, size=n), 40, 99)
    good_pdb = _ca_pdb(good_coords, seq, good_b)

    # caution: displace the last third of the helix sideways + moderate pLDDT
    c = _rng(2)
    caution_coords = base.copy()
    tail = slice(2 * n // 3, n)
    caution_coords[tail] += np.array([9.0, 3.0, 0.0])
    caution_coords += c.normal(scale=0.3, size=base.shape)
    caution_b = np.clip(c.normal(loc=75, scale=6, size=n), 30, 95)
    caution_pdb = _ca_pdb(caution_coords, seq, caution_b)

    # mismatch: unrelated extended fold + low pLDDT
    m = _rng(3)
    mismatch_coords = _extended(n) + m.normal(scale=0.3, size=base.shape)
    mismatch_b = np.clip(m.normal(loc=55, scale=8, size=n), 20, 80)
    mismatch_pdb = _ca_pdb(mismatch_coords, seq, mismatch_b)

    return {
        "Good self-consistency (PASS)": (
            design_pdb, good_pdb,
            "Synthetic control — refold reproduces the designed helix closely "
            "with high pLDDT.",
        ),
        "Partial disagreement (CAUTION)": (
            design_pdb, caution_pdb,
            "Synthetic control — one end of the helix is displaced; moderate "
            "pLDDT.",
        ),
        "Refold disagrees (FAIL)": (
            design_pdb, mismatch_pdb,
            "Synthetic control — the refold adopts an unrelated extended fold "
            "with low pLDDT.",
        ),
    }


def build_multi_example() -> tuple[str, list[tuple[str, str]], str]:
    """One designed backbone vs. several refolds — a synthetic best-of-N run.

    Returns (design_pdb, [(refold_name, refold_pdb), ...], description).

    The refolds are engineered so the demo shows all V2 features at once:
    several sequences refold well (PASS/CAUTION), one adopts a wrong fold
    (FAIL), and a shared mobile loop (residues 30–36) deviates in most refolds,
    producing a clear consensus **hotspot** even for otherwise-good designs.
    """
    n = 60
    seq = _SEQ[:n]
    base = _ideal_helix(n)
    design_pdb = _ca_pdb(base, seq, np.zeros(n))
    loop = slice(29, 36)  # shared mobile loop → consensus hotspot

    refolds: list[tuple[str, str]] = []

    # Four "good" sequences: tight overall, but all wobble at the shared loop.
    for i in range(4):
        rng = _rng(100 + i)
        coords = base + rng.normal(scale=0.35, size=base.shape)
        coords[loop] += rng.normal(scale=3.5, size=(loop.stop - loop.start, 3))
        b = np.clip(rng.normal(loc=90 - i, scale=3, size=n), 40, 99)
        refolds.append((f"seq{i+1}_unrelaxed_rank_00{i+1}_model.pdb",
                        _ca_pdb(coords, seq, b)))

    # One "caution": noisier overall plus the loop.
    rng = _rng(200)
    coords = base + rng.normal(scale=1.1, size=base.shape)
    coords[loop] += rng.normal(scale=4.0, size=(loop.stop - loop.start, 3))
    b = np.clip(rng.normal(loc=76, scale=6, size=n), 30, 95)
    refolds.append(("seq5_unrelaxed_rank_005_model.pdb", _ca_pdb(coords, seq, b)))

    # One "fail": an unrelated extended fold, low pLDDT.
    rng = _rng(300)
    coords = _extended(n) + rng.normal(scale=0.3, size=base.shape)
    b = np.clip(rng.normal(loc=55, scale=8, size=n), 20, 80)
    refolds.append(("seq6_unrelaxed_rank_006_model.pdb", _ca_pdb(coords, seq, b)))

    desc = ("Synthetic best-of-N demo — one designed backbone refolded as 6 "
            "sequences: several reproduce it well, one folds differently, and "
            "residues ~30–36 form a shared deviation hotspot.")
    return design_pdb, refolds, desc


def build_real_example() -> tuple[str, str, str, str]:
    """A real (non-synthetic) self-consistency case bundled as data files.

    Design = **Top7** (PDB **1QYS**), the classic Baker-lab de novo–designed
    protein (Kuhlman et al., *Science* 2003), as a Cα trace. Refold = its
    sequence folded independently by **ESMFold** (via the ESM Atlas API), with
    per-residue pLDDT in the B-factor column (on a 0–1 scale, which DesignCheck
    rescales automatically).

    This is not tuned or generated by DesignCheck — it is a genuine design vs.
    independent-prediction comparison on a real, published design.

    Returns (design_pdb, refold_name, refold_pdb, description).
    """
    import pathlib

    data = pathlib.Path(__file__).parent / "data"
    design = (data / "top7_1qys_design.pdb").read_text()
    refold = (data / "top7_esmfold_refold.pdb").read_text()
    desc = ("REAL data (not synthetic) — Top7, the classic de novo design "
            "(PDB 1QYS), vs. an ESMFold prediction of its sequence. A genuine "
            "self-consistency check; ESMFold pLDDT is on a 0–1 scale and is "
            "rescaled automatically. Set the predictor to ESMFold for its "
            "confidence thresholds.")
    return design, "top7_esmfold_prediction.pdb", refold, desc
