# 🧬 DesignCheck

**A low-friction self-consistency checker for de novo protein design.**

Upload a **designed backbone** and either **one refold** or **many refolds**
(the real best-of-N workflow) and DesignCheck tells you, honestly, whether the
refold(s) reproduce the design:

- **Single pair** — Cα RMSD, **TM-like score**, **core (trimmed) RMSD**,
  **terminus-trimmed RMSD**, coverage, per-residue deviation, an optional
  **motif/constrained-site RMSD**, an advisory pLDDT summary, a **geometry-first
  pass / caution / fail / inconclusive** verdict, and an optional **3D overlay**.
- **Best-of-N** (one design → N refolds, or a **ColabFold result ZIP**) — a
  tabbed report with a **designable rate**, a ranked table of every refold, an
  honest **best-of-N verdict**, **consensus deviation hotspots** flagged as
  *terminus* (often benign) vs *internal* (a real signal), a plain-language
  **diagnosis of why a design fails**, and a downloadable **Markdown QC report**.

No GPU, no external compute, no accounts. Pure Python + NumPy + Streamlit
(the 3D overlay is an optional `py3Dmol` extra; everything else needs nothing).

---

## Why this exists

The modern de novo design loop is modular:

```
RFdiffusion backbone → ProteinMPNN sequence → AF2 / ESMFold / ColabFold refold → FILTER
```

That last **filter** step — "did the refold actually recapitulate the design?"
— is where practitioners repeatedly hit friction. The metrics (scRMSD, pLDDT,
coverage) are well known, but they live scattered across notebooks, hidden
`designability_test.py` helper scripts, PyMOL sessions, and lab-specific
pipelines. People keep asking, in GitHub issues and on Reddit, for the missing
script that just refolds a design and filters by RMSD and pLDDT.

DesignCheck is that missing utility, deliberately kept small: **monomer-first,
upload-and-go, honest verdicts.**

> **Scope note.** DesignCheck reports *pairwise self-consistency*. In Best-of-N
> mode it aggregates that across the refolds you provide (design N sequences,
> keep the best refold) — the way *designability* is actually defined in the
> literature — but it is **not** an experimental designability guarantee, and it
> does not run RFdiffusion / ProteinMPNN / a folder or compute PAE. It compares
> structures you already have.

---

## Quick start

```bash
pip install -r requirements.txt
streamlit run app.py
```

Then open the local URL Streamlit prints. Pick a **built-in example** from the
sidebar — including a **Best-of-N demo (1 design → 6 refolds)** — or upload your
own backbone and one-or-more refolds (individual PDBs or a ColabFold ZIP).

Run the tests:

```bash
pytest -q
```

## The two modes

| You upload | DesignCheck shows |
|---|---|
| 1 backbone + **1** refold | Rich single-pair view: verdict, all metrics, per-residue deviation plot + table, optional 3D overlay, CSV + Markdown report |
| 1 backbone + **N** refolds (or a **ColabFold ZIP**) | Tabbed report — **Summary** (designable rate + diagnosis), **Ranking**, **Hotspots**, **QC report**, **Inspect refold** |

Best-of-N is monomer-first: the longest chain of each refold is compared to the
design automatically, so you don't chain-pick N times. A ColabFold result `.zip`
is expanded to its ranked `*_rank_00N_*.pdb` models; its **relaxed/unrelaxed
duplicates are de-duplicated** (the raw unrelaxed prediction is kept), and other
contents (JSON scores, PNGs, MSAs) are ignored — no PAE parsing.

---

## What you get

| Output | Detail |
|---|---|
| **Verdict** | PASS / CAUTION / FAIL / INCONCLUSIVE — **geometry-driven**, with plain-language reasons |
| **Cα RMSD** | Global RMSD over matched Cα atoms after optimal (Kabsch) superposition |
| **TM-like score** | Length-normalised fold similarity; **> 0.5 = same fold**. Down-weights outliers, so it survives the flexible-region sensitivity that inflates RMSD. *It is the TM-score formula evaluated on the RMSD-optimal superposition — an approximation and slight lower bound on true TM-align, hence "TM-like".* |
| **Core RMSD** | RMSD re-superposed on the best-fitting 90% of residues. A big drop from global RMSD ⇒ a few flexible residues, not a wrong fold. Also **% of residues within 2 Å** |
| **Matched residues & coverage** | Coverage = matched / shorter-chain length — so a great RMSD over few residues can't masquerade as a great design |
| **Motif / constrained-site RMSD** *(optional)* | Motif-superposed Cα RMSD for a residue selection you provide, against the **< 1 Å** motif-scaffolding bar |
| **pLDDT summary** | Mean & median from the refold's B-factor column — shown as **advisory only** |
| **Per-residue deviation plot + table + CSV** | Cα deviation vs. residue number, with the residues that drive the RMSD flagged; motif membership included |

| **Terminus-trimmed RMSD** | RMSD after dropping the 3 flexible residues at each chain end — targets the terminal-flexibility confounder that inflates scRMSD |
| **3D overlay** *(optional)* | Superposed design-vs-refold structures: always downloadable as a two-chain PDB (opens in PyMOL/ChimeraX/Mol*); rendered in-app if `py3Dmol` is installed |

**Best-of-N mode adds:**

| Output | Detail |
|---|---|
| **Designable rate** | Fraction of refolds meeting the literature bar (scRMSD < 2 Å **and** pLDDT > 70) — the batch summary practitioners actually report, with the natural-protein baseline (~0.9 Å) for context |
| **Best-of-N verdict** | The backbone judged by its *best* refold, with a pass/caution/fail tally across all refolds |
| **Refold ranking** | Every refold ranked (verdict, then RMSD, then TM-like score), with `designable` flags and a CSV; unanalysable files listed separately |
| **Consensus deviation hotspots** | Per-design-residue deviation across refolds, ranked by *how many refolds disagree* (median-based, so one wrong-fold refold can't fake a hotspot), each flagged **terminus** or **internal** — plus a plot |
| **Diagnosis panel** | Plain-language read of *why*: designable / borderline / not self-consistent, designable rate, sequence sensitivity, and whether hotspots are flexible **termini** (often benign) or **internal** loops/core (a real signal) |
| **Markdown QC report** | A self-contained `.md` with verdict, designable rate, ranking, terminus-flagged hotspots, diagnosis, thresholds used, and caveats |

### Verdict logic — geometry first

The verdict is driven by **structural agreement**; pLDDT is advisory only.

| Verdict | Rule |
|---|---|
| **PASS** | RMSD ≤ 2.0 Å **and** TM-like score ≥ 0.5 **and** coverage ≥ 80% (pLDDT strong or unavailable) |
| **CAUTION** | RMSD 2.0–4.0 Å, **or** TM-like score 0.45–0.5, **or** coverage 50–80% — **or** geometry passes but pLDDT is only confident-not-strong |
| **FAIL** | RMSD > 4.0 Å, **or** TM-like score < 0.45, **or** coverage < 50%. *(pLDDT alone never causes a FAIL.)* |
| **INCONCLUSIVE** | Too few matched Cα atoms, or matched-region sequence identity < 50% |

Why geometry-first? Published benchmarks find pLDDT and other confidence metrics
are only **weak-to-moderate discriminators** of design success (ROC-AUC ≈
0.66–0.73) and are **topology-dependent** — misfolded designs can still score
pLDDT > 82, and a large fraction of wrong predictions score ≥ 70. So DesignCheck
lets a low pLDDT flag caution but never lets it condemn a design on its own.

These thresholds track literature rules of thumb (scRMSD < 2 Å, scTM > 0.5) but
are **heuristics, not universal truth**, and are **not portable across
predictors** (single-sequence ESMFold vs MSA-based AF2/ColabFold). Always read
the per-residue deviation, core RMSD, and TM-like score alongside the single number.

---

## How it handles the messy parts

- **Monomer-first.** Multi-chain files default to the longest protein chain
  with a visible warning; in single-pair mode you can pick another chain. In
  Best-of-N mode the longest chain of each refold is auto-selected. No multimer /
  interface PAE logic on purpose.
- **Robust batches.** A malformed or incomparable refold becomes a *skipped*
  row with the reason shown — it never aborts the whole run. ColabFold ZIPs are
  expanded by rank, **relaxed/unrelaxed duplicates de-duplicated**; bad ZIPs
  degrade gracefully to "nothing found".
- **Residue matching.** Fast path pairs residues by `(resSeq, insertion code)`.
  If numbering doesn't line up (renumbered structures), it falls back to a
  global sequence alignment and pairs identical aligned positions. The UI shows
  which method was used.
- **pLDDT, defensively and modestly.** Parsed from Cα B-factors. If values look
  like a 0–1 scale (some ESMFold/Atlas exports), they're rescaled ×100 and
  flagged. If B-factors exceed 100 the file is recognised as an **experimental
  structure** (not a predictor output), so the bogus "pLDDT" is ignored and the
  verdict falls back to geometry. If the refold has no usable B-factors (e.g. a
  bare designed backbone), pLDDT is reported as unavailable. pLDDT never drives
  the verdict — it does not correlate with flexibility and is a weak
  discriminator.
- **RMSD honesty.** Global Cα RMSD is reported next to TM-like score, core RMSD, and
  "% within 2 Å" so a value inflated by a few flexible residues is obvious
  rather than mistaken for a wrong fold.
- **Admits ambiguity.** Too few matched atoms or a large sequence mismatch
  yields **INCONCLUSIVE** rather than a false PASS/FAIL.
- **Honest framing.** An in-app "How to read this" panel states that this is an
  *N = 1 slice* of best-of-N designability, that pLDDT is weak, and that
  thresholds are not portable across predictors.

---

## Bundled examples

**★ Real example — Top7 (1QYS) vs ESMFold.** A genuine, non-synthetic
self-consistency case: **Top7**, the classic Baker-lab de novo–designed protein
(PDB **1QYS**), as the design, versus an independent **ESMFold** prediction of
its sequence as the refold (bundled in `designcheck/data/`). DesignCheck returns
a clean **PASS** (Cα RMSD ≈ 0.73 Å, TM-like ≈ 0.96, mean pLDDT ≈ 87 — auto-rescaled
from ESMFold's 0–1 scale). This demonstrates the tool on real published data, not
just controls it was tuned to label.

The remaining examples are **deterministic synthetic controls** (generated in
`designcheck/examples.py`, no data files needed), each labelled *synthetic* in
the UI:

**Single-pair:**
- **Good self-consistency (PASS)** — refold reproduces the designed helix
  closely (RMSD ≈ 0.5 Å, TM ≈ 0.96), high pLDDT.
- **Partial disagreement (CAUTION)** — one end of the helix is displaced
  (RMSD ≈ 2.6 Å, TM ≈ 0.60); the *motif* RMSD on the displaced tail stays low,
  correctly revealing a rigid hinge rather than internal distortion.
- **Refold disagrees (FAIL)** — an unrelated extended fold (TM ≈ 0.05), low pLDDT.

**Best-of-N demo (1 design → 6 refolds):** several sequences refold well, one
adopts a wrong fold, and residues ~30–36 form a shared mobile loop — so the
demo shows the ranking, a 100%-consensus hotspot at 30–36, the "designable but
watch the loop" diagnosis, and the QC report all at once.

---

## Project layout

```
DesignCheck/
├─ app.py                     # Streamlit UI (single-pair + best-of-N modes)
├─ designcheck/
│  ├─ pdb_io.py               # PDB parsing, pLDDT, ColabFold ZIP extraction
│  ├─ match.py                # residue matching (by number / sequence alignment), motif
│  ├─ metrics.py              # Kabsch superposition, RMSD, TM-like score, core & motif RMSD
│  ├─ verdict.py              # pass/caution/fail/inconclusive logic
│  ├─ analysis.py             # per-pair analysis + best-of-N ranking, hotspots, diagnosis, designable rate
│  ├─ report.py               # Markdown QC report
│  ├─ overlay.py              # superposed-PDB export + optional py3Dmol overlay
│  ├─ examples.py             # synthetic single-pair + best-of-N demos
│  └─ ui_helpers.py           # residue table + CSV export
├─ tests/                     # metrics, matching, verdict, multi-refold, production features
├─ requirements.txt
├─ FEATURE_ROADMAP.md         # research-backed feature prioritization
└─ README.md
```

Everything is pure Python + NumPy + pandas (ZIP handling uses the standard
library); no Biopython/Biotite/PyMOL/GPU dependency, so it runs anywhere
Streamlit does. `py3Dmol` is an **optional** extra for the in-app 3D overlay.

---

## Roadmap (deliberately out of scope)

- Secondary-structure (DSSP) assignment for hotspot context (needs a dependency)
- Folder-wide batch dashboard across *many designs* (this handles many refolds
  of *one* design)
- Interface PAE / ipTM for binders and multimers (needs PAE JSON; multimer-specific)
- Running RFdiffusion / ProteinMPNN / ESMFold, docking, PyRosetta, developability
  filters — kept out to stay a dependency-light post-processing QC tool
- Backbone-atom (N, Cα, C) motif RMSD and full TM-align-style superposition

Delivered: **TM-like score**, **geometry-first verdict with advisory pLDDT**,
**motif RMSD**, **core & terminus-trimmed RMSD**; **best-of-N mode** with
ranking, **ColabFold ZIP** ingestion (with relaxed/unrelaxed de-dup),
**consensus terminus-aware hotspots**, a **why-it-fails diagnosis**, a
**designable rate**, a tabbed **QC report**, **experimental-structure
detection**, and an optional **3D overlay**. See
[`IMPROVEMENT_PLAN.md`](IMPROVEMENT_PLAN.md) and
[`FEATURE_ROADMAP.md`](FEATURE_ROADMAP.md) for the prioritization and research
sources.
