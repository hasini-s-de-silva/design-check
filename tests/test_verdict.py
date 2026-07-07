"""Verdict engine and end-to-end example behaviour."""

from designcheck.examples import build_examples
from designcheck.match import match_residues
from designcheck.metrics import superpose
from designcheck.pdb_io import parse_pdb, summarise_plddt
from designcheck.verdict import decide


def _run(design_text, refold_text, predictor="AF2/ColabFold"):
    d = parse_pdb(design_text).longest_chain()
    r = parse_pdb(refold_text).longest_chain()
    m = match_residues(d, r)
    sup = superpose(m.design_ca, m.refold_ca)
    p = summarise_plddt(r.bfactors)
    return decide(
        rmsd=sup.rmsd, coverage=m.coverage, n_matched=m.n_matched,
        plddt_available=p.available, plddt_mean=p.mean,
        predictor=predictor, seq_identity=m.seq_identity,
    ), sup, p


def test_examples_produce_expected_verdicts():
    ex = build_examples()
    good_v, _, _ = _run(*ex["Good self-consistency (PASS)"][:2])
    caution_v, _, _ = _run(*ex["Partial disagreement (CAUTION)"][:2])
    fail_v, _, _ = _run(*ex["Refold disagrees (FAIL)"][:2])
    assert good_v.label == "PASS"
    assert caution_v.label == "CAUTION"
    assert fail_v.label == "FAIL"


def test_example_pdbs_parse_all_residues():
    # Guards the fixed-width PDB column format in examples._ca_pdb: all 60
    # residues must match by number with real (non-'X') residue types.
    ex = build_examples()
    d = parse_pdb(ex["Good self-consistency (PASS)"][0]).longest_chain()
    r = parse_pdb(ex["Good self-consistency (PASS)"][1]).longest_chain()
    m = match_residues(d, r)
    assert m.method == "residue-number"
    assert m.n_matched == 60
    assert "X" not in d.sequence


def test_plddt_parsed_from_bfactor():
    ex = build_examples()
    _, _, p = _run(*ex["Good self-consistency (PASS)"][:2])
    assert p.available
    assert 80 <= p.mean <= 99


def test_bare_backbone_has_no_plddt():
    ex = build_examples()
    design_text = ex["Good self-consistency (PASS)"][0]
    d = parse_pdb(design_text).longest_chain()
    p = summarise_plddt(d.bfactors)
    assert not p.available


def test_inconclusive_on_too_few_atoms():
    v = decide(rmsd=1.0, coverage=1.0, n_matched=5,
               plddt_available=True, plddt_mean=90)
    assert v.label == "INCONCLUSIVE"


def test_inconclusive_on_sequence_mismatch():
    v = decide(rmsd=1.0, coverage=1.0, n_matched=50,
               plddt_available=True, plddt_mean=90, seq_identity=0.2)
    assert v.label == "INCONCLUSIVE"


def test_esmfold_thresholds_are_lower():
    # pLDDT 72: passes under ESMFold (≥70) but is only caution under AF2 (<80).
    af2 = decide(rmsd=1.0, coverage=0.95, n_matched=60,
                 plddt_available=True, plddt_mean=72, predictor="AF2/ColabFold")
    esm = decide(rmsd=1.0, coverage=0.95, n_matched=60,
                 plddt_available=True, plddt_mean=72, predictor="ESMFold")
    assert af2.label == "CAUTION"
    assert esm.label == "PASS"


def test_plddt_rescaling_0_to_1():
    import numpy as np
    # Values on a 0-1 scale get rescaled to 0-100.
    p = summarise_plddt(np.array([0.9, 0.85, 0.95, 0.8]))
    assert p.available and p.rescaled
    assert 80 <= p.mean <= 95
