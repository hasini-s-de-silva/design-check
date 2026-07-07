"""Superposition / RMSD correctness."""

import numpy as np

from designcheck.metrics import kabsch, superpose


def test_identity_rmsd_zero():
    coords = np.random.default_rng(0).normal(size=(40, 3))
    sup = superpose(coords, coords)
    assert sup.rmsd < 1e-9
    assert np.allclose(sup.per_residue_dev, 0, atol=1e-9)


def test_rmsd_invariant_to_rigid_motion():
    rng = np.random.default_rng(1)
    coords = rng.normal(size=(50, 3))
    # A proper rotation + translation should not change the optimal RMSD (0).
    R = kabsch(rng.normal(size=(50, 3)), rng.normal(size=(50, 3)))
    moved = coords @ R + np.array([10.0, -5.0, 3.0])
    sup = superpose(coords, moved)
    assert sup.rmsd < 1e-6


def test_known_deviation():
    # Shift every point by 1 Å along x; after superposition (a pure
    # translation) the RMSD should be ~0 because the shift is removable.
    coords = np.random.default_rng(2).normal(size=(30, 3))
    shifted = coords + np.array([1.0, 0.0, 0.0])
    sup = superpose(coords, shifted)
    assert sup.rmsd < 1e-6


def test_nonremovable_deviation():
    # A single displaced atom cannot be fully removed by rigid superposition,
    # so RMSD must be strictly positive.
    coords = np.random.default_rng(3).normal(size=(30, 3)) * 5
    perturbed = coords.copy()
    perturbed[0] += np.array([5.0, 0.0, 0.0])
    sup = superpose(coords, perturbed)
    assert sup.rmsd > 0.1
