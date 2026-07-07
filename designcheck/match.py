"""Residue matching between a designed chain and a refolded chain.

Two strategies, transparent about which was used:

1. **By residue number** — pair residues that share the same (resseq, icode).
   This is the fast, exact path when the refold preserves the design's
   numbering. It also naturally handles missing loops (unmatched residues are
   simply dropped from the comparison).

2. **By sequence alignment** — when numbering does not line up, align the two
   one-letter sequences (Needleman–Wunsch) and pair the aligned, identical
   positions. Handles renumbered structures and truncations.

We compute both and keep whichever matches more residues, so the caller always
gets the best available correspondence plus a label describing it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .pdb_io import Chain, Residue


@dataclass
class MatchResult:
    method: str                 # "residue-number" or "sequence-alignment"
    pairs: list[tuple[Residue, Residue]]
    coverage: float             # matched / min(len design, len refold)
    n_design: int
    n_refold: int
    seq_identity: float         # identity over matched pairs

    @property
    def n_matched(self) -> int:
        return len(self.pairs)

    @property
    def design_ca(self) -> np.ndarray:
        if not self.pairs:
            return np.empty((0, 3))
        return np.vstack([d.ca for d, _ in self.pairs])

    @property
    def refold_ca(self) -> np.ndarray:
        if not self.pairs:
            return np.empty((0, 3))
        return np.vstack([r.ca for _, r in self.pairs])


def _coverage(n_matched: int, n_design: int, n_refold: int) -> float:
    denom = min(n_design, n_refold)
    return (n_matched / denom) if denom else 0.0


def _identity(pairs: list[tuple[Residue, Residue]]) -> float:
    if not pairs:
        return 0.0
    same = sum(1 for d, r in pairs if d.one_letter == r.one_letter)
    return same / len(pairs)


def match_by_number(design: Chain, refold: Chain) -> MatchResult:
    """Pair residues that share (resseq, icode)."""
    refold_index = {r.res_id: r for r in refold.residues}
    pairs: list[tuple[Residue, Residue]] = []
    for d in design.residues:
        r = refold_index.get(d.res_id)
        if r is not None:
            pairs.append((d, r))
    return MatchResult(
        method="residue-number",
        pairs=pairs,
        coverage=_coverage(len(pairs), len(design), len(refold)),
        n_design=len(design),
        n_refold=len(refold),
        seq_identity=_identity(pairs),
    )


def _needleman_wunsch(a: str, b: str, match=1, mismatch=-1, gap=-1):
    """Global alignment, returns list of (i, j) aligned index pairs.

    Positions aligned to a gap are omitted (we only want paired columns).
    Simple O(n*m) implementation — fine for single protein chains.
    """
    n, m = len(a), len(b)
    # Score matrix.
    score = np.zeros((n + 1, m + 1))
    score[:, 0] = np.arange(n + 1) * gap
    score[0, :] = np.arange(m + 1) * gap
    for i in range(1, n + 1):
        ai = a[i - 1]
        for j in range(1, m + 1):
            diag = score[i - 1, j - 1] + (match if ai == b[j - 1] else mismatch)
            score[i, j] = max(diag, score[i - 1, j] + gap, score[i, j - 1] + gap)

    # Traceback.
    pairs: list[tuple[int, int]] = []
    i, j = n, m
    while i > 0 and j > 0:
        cur = score[i, j]
        if cur == score[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch):
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif cur == score[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def match_by_sequence(design: Chain, refold: Chain) -> MatchResult:
    """Align sequences and pair aligned positions with identical residues."""
    aligned = _needleman_wunsch(design.sequence, refold.sequence)
    pairs: list[tuple[Residue, Residue]] = []
    for i, j in aligned:
        d, r = design.residues[i], refold.residues[j]
        # Only pair columns where the residue type matches; mismatched
        # columns are ambiguous and excluded from the superposition.
        if d.one_letter == r.one_letter and d.one_letter != "X":
            pairs.append((d, r))
    return MatchResult(
        method="sequence-alignment",
        pairs=pairs,
        coverage=_coverage(len(pairs), len(design), len(refold)),
        n_design=len(design),
        n_refold=len(refold),
        seq_identity=_identity(pairs),
    )


def parse_residue_ranges(text: str) -> set[int]:
    """Parse a motif spec like '10-25, 40, 55-60' into a set of residue numbers.

    Whitespace-tolerant. Ignores empty tokens. Raises ValueError on a token that
    is neither an integer nor an int-int range, so the UI can show a clear error.
    """
    result: set[int] = set()
    if not text or not text.strip():
        return result
    for tok in text.replace(";", ",").split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "-" in tok.lstrip("-"):
            # Range a-b (support negative-free residue numbers only).
            lo_s, hi_s = tok.split("-", 1)
            lo, hi = int(lo_s), int(hi_s)
            if hi < lo:
                lo, hi = hi, lo
            result.update(range(lo, hi + 1))
        else:
            result.add(int(tok))
    return result


def motif_mask(match: MatchResult, motif_resseqs: set[int]) -> np.ndarray:
    """Boolean mask over matched pairs whose *design* residue is in the motif."""
    if not motif_resseqs or not match.pairs:
        return np.zeros(len(match.pairs), dtype=bool)
    return np.array(
        [d.resseq in motif_resseqs for d, _ in match.pairs], dtype=bool
    )


def match_residues(design: Chain, refold: Chain) -> MatchResult:
    """Best available correspondence between two chains.

    Tries residue-number matching first (exact, cheap). If that matches every
    residue of the shorter chain, we're done. Otherwise also try a sequence
    alignment and keep whichever yields more matched pairs.
    """
    by_num = match_by_number(design, refold)
    denom = min(len(design), len(refold))
    if denom and by_num.n_matched == denom:
        return by_num

    by_seq = match_by_sequence(design, refold)
    return by_seq if by_seq.n_matched > by_num.n_matched else by_num
