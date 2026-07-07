"""V3 production features: ColabFold dedup, experimental B-factors,
designable rate, terminus-aware RMSD/diagnosis, enriched report, 3D overlay."""

import numpy as np

from designcheck.analysis import (
    NATURAL_SCRMSD,
    analyze_pair,
    consensus_hotspots,
    designability,
    deviation_hotspots,
    diagnose,
    terminal_resseqs,
)
from designcheck.examples import (
    _SEQ,
    _ca_pdb,
    _ideal_helix,
    build_multi_example,
)
from designcheck.metrics import terminus_trimmed_rmsd
from designcheck.overlay import overlay_html, py3dmol_available, superposed_pdb
from designcheck.pdb_io import (
    dedupe_colabfold_models,
    parse_pdb,
    summarise_plddt,
)
from designcheck.report import build_markdown_report


def _multi():
    design_pdb, refolds, _ = build_multi_example()
    dchain = parse_pdb(design_pdb).longest_chain()
    results = [analyze_pair(dchain, parse_pdb(p).longest_chain(), n)
               for n, p in refolds]
    return dchain, results


# --- F1: ColabFold relaxed/unrelaxed dedup --------------------------------

def test_dedupe_prefers_unrelaxed_and_counts_drops():
    entries = [
        ("job_relaxed_rank_001_model_3.pdb", "R1"),
        ("job_unrelaxed_rank_001_model_3.pdb", "U1"),
        ("job_unrelaxed_rank_002_model_1.pdb", "U2"),
        ("job_relaxed_rank_002_model_1.pdb", "R2"),
    ]
    deduped, notes = dedupe_colabfold_models(entries)
    names = [n for n, _ in deduped]
    assert names == ["job_unrelaxed_rank_001_model_3.pdb",
                     "job_unrelaxed_rank_002_model_1.pdb"]
    # The kept text is the unrelaxed one even when relaxed came first.
    assert dict(deduped)["job_unrelaxed_rank_002_model_1.pdb"] == "U2"
    assert notes and "2" in notes[0]


def test_dedupe_passes_through_non_colabfold():
    entries = [("a.pdb", "A"), ("b.pdb", "B")]
    deduped, notes = dedupe_colabfold_models(entries)
    assert [n for n, _ in deduped] == ["a.pdb", "b.pdb"]
    assert notes == []


def test_dedupe_keeps_distinct_ranks():
    entries = [(f"j_unrelaxed_rank_00{i}_model_1.pdb", str(i)) for i in range(1, 6)]
    deduped, _ = dedupe_colabfold_models(entries)
    assert len(deduped) == 5


# --- F4: experimental B-factor detection ----------------------------------

def test_experimental_bfactors_flagged_not_meaningful():
    # B-factors > 100 cannot be pLDDT → experimental structure.
    coords = _ideal_helix(20)
    bf = np.linspace(15, 140, 20)  # real crystallographic B-factors
    pdb = _ca_pdb(coords, _SEQ[:20], bf)
    chain = parse_pdb(pdb).longest_chain()
    p = summarise_plddt(chain.bfactors)
    assert p.available
    assert not p.meaningful
    assert not p.usable
    assert "experimental" in p.note.lower()


def test_normal_plddt_is_usable():
    coords = _ideal_helix(20)
    bf = np.full(20, 88.0)
    chain = parse_pdb(_ca_pdb(coords, _SEQ[:20], bf)).longest_chain()
    p = summarise_plddt(chain.bfactors)
    assert p.usable and p.meaningful


def test_experimental_structure_verdict_is_geometry_only():
    # A perfect-geometry refold with experimental B-factors must not be
    # dragged down by a bogus "pLDDT"; it should still be designable.
    coords = _ideal_helix(50)
    design = parse_pdb(_ca_pdb(coords, _SEQ[:50], np.zeros(50))).longest_chain()
    refold = parse_pdb(_ca_pdb(coords, _SEQ[:50], np.linspace(20, 130, 50))).longest_chain()
    r = analyze_pair(design, refold, "xtal.pdb")
    assert np.isnan(r.mean_plddt)          # not treated as pLDDT
    assert r.is_designable                  # geometry is perfect


# --- F2: designable rate --------------------------------------------------

def test_designable_rate_counts_scrmsd_and_plddt():
    _, results = _multi()
    d = designability(results)
    # Only refolds with rmsd<2 AND plddt>70 count.
    manual = sum(1 for r in results
                 if r.ok and r.rmsd < 2.0
                 and not (r.plddt.usable and r.plddt.mean <= 70))
    assert d.n_designable == manual
    assert 0.0 <= d.designable_rate <= 1.0
    assert d.n_designable >= 1


def test_is_designable_property():
    _, results = _multi()
    best = designability(results).best
    assert best.is_designable == (best.rmsd < 2.0)


# --- F3: terminus-aware RMSD and diagnosis --------------------------------

def test_terminus_trimmed_rmsd_ignores_flexible_ends():
    rng = np.random.default_rng(0)
    design = rng.normal(size=(60, 3)) * 8
    refold = design.copy()
    refold[:3] += 20.0     # N-terminus flies off
    refold[-3:] += 20.0    # C-terminus flies off
    from designcheck.metrics import superpose
    glob = superpose(design, refold).rmsd
    trimmed, n = terminus_trimmed_rmsd(design, refold, k=3)
    assert trimmed < glob      # trimming the ends helps a lot
    assert n == 54


def test_terminal_resseqs():
    _, results = _multi()
    design_pdb, _, _ = build_multi_example()
    dchain = parse_pdb(design_pdb).longest_chain()
    term = terminal_resseqs(dchain, k=3)
    assert term == {1, 2, 3, 58, 59, 60}


def _multi_with_hotspot(region_slice, seed0=500):
    """Build one design + 4 refolds that all deviate in a chosen region."""
    n = 60
    seq = _SEQ[:n]
    base = _ideal_helix(n)
    design = parse_pdb(_ca_pdb(base, seq, np.zeros(n))).longest_chain()
    results = []
    for i in range(4):
        rng = np.random.default_rng(seed0 + i)
        coords = base + rng.normal(scale=0.3, size=base.shape)
        coords[region_slice] += rng.normal(scale=4.0,
                                           size=(region_slice.stop - region_slice.start, 3))
        b = np.full(n, 90.0)
        rc = parse_pdb(_ca_pdb(coords, seq, b)).longest_chain()
        results.append(analyze_pair(design, rc, f"seq{i}.pdb"))
    return design, results


def test_diagnosis_flags_terminal_hotspot_as_benign():
    design, results = _multi_with_hotspot(slice(0, 4))  # N-terminus
    term = terminal_resseqs(design)
    text = " ".join(diagnose(results, deviation_hotspots(results),
                             design_length=len(design),
                             terminus_resseqs=term)).lower()
    assert "termini" in text


def test_diagnosis_flags_internal_hotspot_as_serious():
    design, results = _multi_with_hotspot(slice(28, 34))  # internal loop
    term = terminal_resseqs(design)
    text = " ".join(diagnose(results, deviation_hotspots(results),
                             design_length=len(design),
                             terminus_resseqs=term)).lower()
    assert "internal" in text


def test_diagnosis_reports_designable_rate_and_baseline():
    design, results = _multi()
    text = " ".join(diagnose(results, deviation_hotspots(results),
                             design_length=len(design),
                             terminus_resseqs=terminal_resseqs(design))).lower()
    assert "designable rate" in text
    assert f"{NATURAL_SCRMSD:.1f}" in text


# --- F5: enriched report --------------------------------------------------

def test_report_has_rate_thresholds_region_and_timestamp():
    dchain, results = _multi()
    term = terminal_resseqs(dchain)
    md = build_markdown_report("d.pdb", "AF2/ColabFold", results,
                               deviation_hotspots(results),
                               design_length=len(dchain), terminus_resseqs=term,
                               generated_at="2026-07-06 12:00 UTC")
    assert "Designable rate:" in md
    assert "## Thresholds used" in md
    assert "Term-trim RMSD" in md
    assert "Region" in md                 # hotspot region column
    assert "internal" in md               # 30-36 is internal
    assert "2026-07-06 12:00 UTC" in md


# --- F7: 3D overlay -------------------------------------------------------

def test_superposed_pdb_has_two_chains():
    _, results = _multi()
    best = designability(results).best
    pdb = superposed_pdb(best)
    assert "REMARK" in pdb
    a = sum(1 for ln in pdb.splitlines() if ln.startswith("ATOM") and ln[21] == "A")
    b = sum(1 for ln in pdb.splitlines() if ln.startswith("ATOM") and ln[21] == "B")
    assert a == b == best.n_matched


def test_overlay_html_is_optional():
    _, results = _multi()
    best = designability(results).best
    html = overlay_html(superposed_pdb(best))
    if py3dmol_available():
        assert html and "viewer" in html.lower() or html
    else:
        assert html is None
