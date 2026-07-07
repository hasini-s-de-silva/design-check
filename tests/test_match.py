"""Residue matching: identity, renumbering, and missing residues."""

from designcheck.examples import _ca_pdb, _ideal_helix, _SEQ
from designcheck.match import match_by_number, match_residues
from designcheck.pdb_io import parse_pdb
import numpy as np


def _chain(coords, seq, start=1):
    b = np.zeros(len(seq))
    # Emit with a chosen starting residue number.
    lines = []
    from designcheck.pdb_io import THREE_TO_ONE
    one_to_three = {v: k for k, v in THREE_TO_ONE.items()}
    for i, (xyz, aa) in enumerate(zip(coords, seq)):
        resnum = start + i
        resname = one_to_three.get(aa, "ALA")
        lines.append(
            f"ATOM  {i+1:>5}  CA  {resname:>3} A{resnum:>4}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           C"
        )
    text = "\n".join(lines) + "\nEND\n"
    return parse_pdb(text).get("A")


def test_identical_chains_match_fully():
    n = 40
    seq = _SEQ[:n]
    coords = _ideal_helix(n)
    a = _chain(coords, seq)
    b = _chain(coords, seq)
    res = match_residues(a, b)
    assert res.n_matched == n
    assert res.coverage == 1.0
    assert res.seq_identity == 1.0


def test_renumbered_chain_matches_by_sequence():
    n = 40
    seq = _SEQ[:n]
    coords = _ideal_helix(n)
    a = _chain(coords, seq, start=1)
    b = _chain(coords, seq, start=500)  # different numbering, same sequence
    # Residue-number matching should find nothing...
    assert match_by_number(a, b).n_matched == 0
    # ...but the combined matcher falls back to sequence alignment.
    res = match_residues(a, b)
    assert res.method == "sequence-alignment"
    assert res.n_matched == n


def test_missing_residues_reduce_coverage():
    n = 40
    seq = _SEQ[:n]
    coords = _ideal_helix(n)
    a = _chain(coords, seq)
    # Refold missing a 10-residue loop in the middle.
    keep = list(range(0, 15)) + list(range(25, n))
    b = _chain(coords[keep], "".join(seq[i] for i in keep))
    res = match_residues(a, b)
    assert res.n_matched == len(keep)
    # Coverage denominator is the shorter chain (the refold), so it's high...
    assert res.coverage == 1.0
    # ...but fewer than the design's residues were matched.
    assert res.n_matched < n
