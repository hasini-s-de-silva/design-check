"""DesignCheck — a self-consistency checker for a designed backbone vs. its refold.

Given one designed backbone PDB and one refolded-prediction PDB, DesignCheck
reports matched-residue coverage, Cα RMSD after optimal superposition,
per-residue Cα deviation, a pLDDT summary (parsed from B-factors), and a
pass / caution / fail / inconclusive verdict.

This is deliberately a *pairwise self-consistency* checker, not a full
best-of-N backbone "designability" benchmark.
"""

__version__ = "0.1.0"
