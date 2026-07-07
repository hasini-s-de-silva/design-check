"""TM-like score, core RMSD, motif RMSD, and geometry-first verdict behaviour."""

import numpy as np

from designcheck.examples import build_examples
from designcheck.match import (
    match_residues,
    motif_mask,
    parse_residue_ranges,
)
from designcheck.metrics import core_rmsd, motif_rmsd, superpose, tm_d0, tm_score
from designcheck.pdb_io import parse_pdb, summarise_plddt
from designcheck.verdict import decide


# --- TM-like score -------------------------------------------------------------

def test_tm_score_identity_is_one():
    dev = np.zeros(80)
    assert abs(tm_score(dev, l_norm=80) - 1.0) < 1e-9


def test_tm_score_in_unit_interval_and_monotone():
    n = 100
    small = np.full(n, 0.5)
    large = np.full(n, 8.0)
    tm_small = tm_score(small, n)
    tm_large = tm_score(large, n)
    assert 0.0 <= tm_large < tm_small <= 1.0


def test_tm_score_penalises_low_coverage():
    # Same per-residue deviations, but normalising by a longer reference (more
    # unmatched residues) must lower the score.
    dev = np.full(50, 1.0)
    assert tm_score(dev, l_norm=50) > tm_score(dev, l_norm=100)


def test_tm_d0_matches_formula_and_floor():
    assert abs(tm_d0(100) - (1.24 * (100 - 15) ** (1 / 3) - 1.8)) < 1e-9
    assert tm_d0(10) == 0.5  # short-chain floor


def test_tm_score_robust_where_rmsd_is_not():
    # One wildly displaced terminal residue tanks RMSD but barely moves TM-like score.
    dev = np.zeros(100)
    dev[-1] = 30.0
    rmsd = float(np.sqrt(np.mean(dev ** 2)))
    tm = tm_score(dev, 100)
    assert rmsd > 2.0          # RMSD says "bad"
    assert tm > 0.95           # TM-like score says "essentially the same fold"


# --- core RMSD ------------------------------------------------------------

def test_core_rmsd_drops_with_flexible_outliers():
    rng = np.random.default_rng(0)
    design = rng.normal(size=(100, 3)) * 8
    refold = design.copy()
    refold[-10:] += 15.0  # a flexible tail flies off
    sup = superpose(design, refold)
    core = core_rmsd(design, refold, sup.per_residue_dev, keep_fraction=0.9)
    assert core.core_rmsd < sup.rmsd            # trimming helps
    assert core.n_core == 90
    assert core.frac_within_2A < 1.0


def test_core_rmsd_small_input_is_global():
    design = np.random.default_rng(1).normal(size=(5, 3))
    refold = design + 0.1
    sup = superpose(design, refold)
    core = core_rmsd(design, refold, sup.per_residue_dev)
    assert core.keep_fraction == 1.0
    assert core.n_core == 5


# --- motif RMSD & parsing -------------------------------------------------

def test_parse_residue_ranges():
    assert parse_residue_ranges("10-12, 40, 55-56") == {10, 11, 12, 40, 55, 56}
    assert parse_residue_ranges("  ") == set()
    assert parse_residue_ranges("7") == {7}


def test_parse_residue_ranges_rejects_garbage():
    import pytest
    with pytest.raises(ValueError):
        parse_residue_ranges("10-abc")


def test_motif_rmsd_reflects_internal_distortion_not_rigid_offset():
    # Motif RMSD superposes on the motif itself, so a rigid offset is invisible;
    # only *internal* distortion of the motif region shows up. Region A is
    # untouched (fits ~perfectly); region B has non-removable internal noise.
    rng = np.random.default_rng(7)
    design = rng.normal(size=(60, 3)) * 8
    refold = design.copy()
    refold[40:60] += rng.normal(scale=1.5, size=(20, 3))  # internal distortion

    mask_a = np.zeros(60, dtype=bool); mask_a[0:20] = True
    mask_b = np.zeros(60, dtype=bool); mask_b[40:60] = True
    rms_a, n_a = motif_rmsd(design, refold, mask_a)
    rms_b, n_b = motif_rmsd(design, refold, mask_b)
    assert n_a == 20 and n_b == 20
    assert rms_a < 1e-6            # untouched region fits exactly
    assert rms_b > rms_a           # distorted region does not


def test_motif_mask_selects_by_design_resseq():
    ex = build_examples()
    d = parse_pdb(ex["Good self-consistency (PASS)"][0]).longest_chain()
    r = parse_pdb(ex["Good self-consistency (PASS)"][1]).longest_chain()
    m = match_residues(d, r)
    mask = motif_mask(m, parse_residue_ranges("10-19"))
    assert mask.sum() == 10


def test_motif_rmsd_too_few_residues_is_nan():
    ex = build_examples()
    d = parse_pdb(ex["Good self-consistency (PASS)"][0]).longest_chain()
    r = parse_pdb(ex["Good self-consistency (PASS)"][1]).longest_chain()
    m = match_residues(d, r)
    mask = motif_mask(m, {1})  # single residue
    val, n = motif_rmsd(m.design_ca, m.refold_ca, mask)
    assert np.isnan(val)
    assert n == 1


# --- geometry-first verdict ----------------------------------------------

def test_low_plddt_cannot_force_fail():
    # Excellent geometry, terrible pLDDT → at worst CAUTION, never FAIL.
    v = decide(rmsd=0.8, coverage=0.98, n_matched=80,
               plddt_available=True, plddt_mean=30.0,
               predictor="AF2/ColabFold", tm_score=0.95)
    assert v.label in ("PASS", "CAUTION")
    assert v.label != "FAIL"


def test_low_plddt_downgrades_pass_to_caution():
    strong = decide(rmsd=0.8, coverage=0.98, n_matched=80,
                    plddt_available=True, plddt_mean=95.0, tm_score=0.95)
    weak = decide(rmsd=0.8, coverage=0.98, n_matched=80,
                  plddt_available=True, plddt_mean=60.0, tm_score=0.95)
    assert strong.label == "PASS"
    assert weak.label == "CAUTION"


def test_bad_tm_score_fails_even_with_ok_rmsd():
    # A low TM-like score signals a wrong fold and should fail.
    v = decide(rmsd=1.5, coverage=0.95, n_matched=80,
               plddt_available=True, plddt_mean=90.0, tm_score=0.30)
    assert v.label == "FAIL"


def test_examples_geometry_first_verdicts_unchanged():
    ex = build_examples()

    def run(key):
        d = parse_pdb(ex[key][0]).longest_chain()
        r = parse_pdb(ex[key][1]).longest_chain()
        m = match_residues(d, r)
        s = superpose(m.design_ca, m.refold_ca)
        p = summarise_plddt(r.bfactors)
        tm = tm_score(s.per_residue_dev, m.n_design)
        return decide(rmsd=s.rmsd, coverage=m.coverage, n_matched=m.n_matched,
                      plddt_available=p.available, plddt_mean=p.mean,
                      seq_identity=m.seq_identity, tm_score=tm).label

    assert run("Good self-consistency (PASS)") == "PASS"
    assert run("Partial disagreement (CAUTION)") == "CAUTION"
    assert run("Refold disagrees (FAIL)") == "FAIL"
