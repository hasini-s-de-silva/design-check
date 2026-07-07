# DesignCheck — Feature Roadmap (production-quality QC)

Goal: make DesignCheck a serious, polished post-processing QC tool for de novo
protein design outputs (RFdiffusion → ProteinMPNN → AF2/ESMFold/ColabFold →
**filter**), not a toy. This roadmap is grounded in targeted research on how
practitioners actually triage designs and where the workflow still hurts.

## Research provenance

Targeted web research (July 2026), cross-checked against `deep-research-report.md`
and the field literature. Load-bearing findings:

- **Designability is a rate.** The field-standard summary is *the fraction of
  designs passing* scRMSD < 2 Å **and** pLDDT > 70 — not a single best number.
  Natural proteins refold at scRMSD ≈ 0.90 Å, a useful sanity baseline.
  ([PMC12817478](https://pmc.ncbi.nlm.nih.gov/articles/PMC12817478/), field convention)
- **The pipeline doesn't say *why* a design fails.** An explicitly stated gap —
  self-consistency gives a number, not a cause. Diagnosis + hotspots are exactly
  the differentiator. ([rewire.it 2026](https://rewire.it/blog/protein-design-foundation-models-in-2026/))
- **Flexible loops and termini inflate scRMSD**; disordered/terminal regions
  cause misalignment and "inflated scRMSD," and the designability definition
  favours rigid folds. Terminus/loop-aware reporting is credible and high-value.
  ([Korbeld et al. 2026](https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full),
  [Flexibility-conditioned design 2025](https://arxiv.org/html/2508.18211v1))
- **ColabFold result ZIPs ship both `_relaxed_` and `_unrelaxed_` copies of the
  same 5 ranked models**, plus MSA/JSON/PNG noise. Ingesting all `.pdb` entries
  double-counts predictions.
  ([EBI ColabFold outputs](https://www.ebi.ac.uk/training/online/courses/alphafold/advanced-modeling-and-applications-of-predicted-protein-structures/customising-alphafold-structure-predictions/outputs-from-colabfold/),
  [Biowulf](https://hpc.nih.gov/apps/colabfold.html))
- **pLDDT lives in the B-factor column** and is a weak, topology-dependent
  discriminator (already handled: advisory-only, 0–1 rescale). Tools that expect
  real B-factors misread it — a caveat worth stating.
- **In-browser 3D (py3Dmol/stmol) exists but pulls 3Dmol.js from a CDN** and is
  not installed here — so any overlay must be optional/graceful, never a hard
  dependency. ([stmol](https://github.com/napoles-uach/stmol))

## 1. Pain points DesignCheck already solves

- Upload two PDBs (or many) and get an honest verdict without a notebook.
- Cα RMSD, **TM-score (scTM)**, coverage, **core (trimmed) RMSD**, per-residue
  deviation — the standard self-consistency numbers in one place.
- **Geometry-first verdict; pLDDT advisory** (never forces a FAIL) — matches the
  evidence that confidence metrics are weak discriminators.
- **Best-of-N** across refolds with ranking, **consensus hotspots**, a
  plain-language **diagnosis**, and a **Markdown QC report**.
- **Motif / constrained-site RMSD** against the < 1 Å bar.
- Defensive parsing: residue matching (number → sequence-alignment), 0–1 pLDDT
  rescale, INCONCLUSIVE for ambiguous inputs, per-file failure isolation.
- ColabFold ZIP ingestion (rank-ordered) — but see the dedup gap below.

## 2. Remaining pain points in the RFdiffusion/MPNN/AF2/ColabFold workflow

| # | Pain point | Evidence |
|---|---|---|
| P1 | **Messy ColabFold ZIPs** double-count relaxed+unrelaxed models; batch ZIPs mix proteins. | EBI/Biowulf output docs |
| P2 | **No designability *rate*** — the actual batch summary practitioners report. | field convention |
| P3 | **"Why did it fail?"** — scRMSD gives a number, not a cause (terminus vs loop vs global). | rewire.it 2026 |
| P4 | **Terminal/loop flexibility inflates RMSD**, causing false FAILs on good cores. | Korbeld 2026 |
| P5 | **No visual** — reviewers want to *see* the overlay, not just read a number. | practitioner norm |
| P6 | **Trust/polish** — a serious tool needs strong errors, explicit thresholds, and screenshot-quality UI. | production bar |
| P7 | No sanity baseline (is 1.5 Å good?) — natural proteins ≈ 0.90 Å. | PMC12817478 |

## 3. Feature candidates, ranked

Scored on **User value**, **Build effort** (lower = cheaper), **Credibility**.

| Feature | Value | Effort | Cred. | Verdict |
|---|---|---|---|---|
| **F1. ColabFold relaxed/unrelaxed dedup + smart ingestion** (P1) | High | Low | High | **Build** |
| **F2. Designability rate + clearer best-of-N summary header** (P2, P7) | High | Low | High | **Build** |
| **F3. Terminus/loop-aware hotspots + diagnosis + terminus-trimmed RMSD** (P3, P4) | High | Med | High | **Build** |
| **F4. Stronger error messages & caveats** (experimental-B-factor detection, mismatch, all-fail) (P6) | Med | Low | High | **Build** |
| **F5. Richer Markdown QC report** (designability rate, thresholds block, terminus classification, baseline) (P6) | Med-High | Low | High | **Build** |
| **F6. Cleaner UI: tabs + summary cards for screenshot quality** (P6) | High | Med | Med | **Build** |
| **F7. Optional 3D overlay (py3Dmol if present) + always-on "download superposed PDB"** (P5) | Med-High | Med | Med | **Build (graceful)** |
| F8. Secondary-structure (DSSP) assignment for hotspot context | Med | High | High | Later (dependency) |
| F9. Multi-*design* batch dashboard (many backbones) | Med | High | Med | Later (scope) |
| F10. Boltz-2 / Chai-1 / AF3 predictor presets | Low | Low | Med | Later (thresholds not settled) |

## 4. What NOT to build yet

- **Running RFdiffusion / ProteinMPNN / ESMFold / AF2** — the whole point is
  dependency-light post-processing of outputs you already have.
- **Binder / multimer PAE, ipTM, interface metrics** — needs PAE JSON and is a
  different (multimer) problem; keep the monomer-first contract.
- **Docking / PyRosetta / developability filters** — sequence-level and
  wet-lab-developability concerns are a separate tool.
- **Heavy structural deps (Biopython/Biotite/DSSP/MDAnalysis)** — stay pure
  NumPy/pandas + stdlib. 3D overlay stays *optional*.
- **Secondary-structure assignment** — valuable (F8) but needs a dependency;
  approximate terminus/loop reasoning first.

## 5. This iteration — implementing F1–F7

All with tests. Net effect: correct handling of real ColabFold dumps, the
batch metric practitioners actually cite, a diagnosis that explains *why* and
distinguishes flexible-terminus noise from genuine disagreement, an optional
visual, a report you'd paste into a notebook, and a UI that screenshots like a
product.
