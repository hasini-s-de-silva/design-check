# DesignCheck — Project Overview

*A lightweight, honest quality-control tool for de novo protein design outputs.*

---

## 1. What DesignCheck is

DesignCheck is a small Streamlit web app that answers one focused question:

> **Does a designed protein sequence fold back into the backbone it was designed for — and is that comparison itself trustworthy?**

You give it two things you already have: a **designed backbone** (a PDB) and one or more **refolded predictions** of a sequence designed for that backbone (PDBs from AlphaFold2/ColabFold or ESMFold). DesignCheck superimposes them, measures how well the refold reproduces the design, and returns interpretable numbers plus a plain-language verdict — **Pass / Caution / Fail / Inconclusive** — with the reasons spelled out.

It runs with no GPU, no external compute, and no accounts. The core is pure Python + NumPy + pandas; structure parsing and superposition are implemented directly, so there is nothing heavy to install. An in-app 3D overlay is available as an optional extra.

DesignCheck is a **post-processing QC tool**. It does not generate structures, design sequences, or run a folding model. It reads outputs those tools already produced and helps you decide what to keep.

---

## 2. The real workflow pain point it solves

The modern de novo design loop is modular:

```
RFdiffusion / generator  →  ProteinMPNN (sequence design)  →  AF2 / ESMFold / ColabFold (refold)  →  FILTER
```

That last **FILTER** step is the bottleneck. A generator proposes a backbone, ProteinMPNN designs sequences for it, and a structure predictor refolds those sequences. Only the designs whose refold **agrees** with the intended backbone are worth ordering and testing in the lab.

The metrics for this step — self-consistency RMSD (scRMSD), TM-score, pLDDT — are well known. The **pain** is that they are scattered across notebooks, hidden `designability_test.py`-style helper scripts, PyMOL sessions, TM-align binaries, and lab-specific pipelines. Practitioners repeatedly ask, in public GitHub issues and forums, for the missing script that simply refolds a design and filters by RMSD and pLDDT, and for help interpreting the numbers when a design behaves unexpectedly.

DesignCheck replaces the "open two PDBs, write a notebook, parse B-factors, superimpose, and eyeball whether this is fine" ritual with a single upload-and-go tool that also tells you **why** a design looks good or bad and **whether the comparison is even reliable**.

---

## 3. Who it is for

- **De novo protein designers** running RFdiffusion / ProteinMPNN / AlphaFold / ESMFold / ColabFold who need to triage many candidate designs quickly.
- **Structural biologists and computational biologists** who want a fast, transparent self-consistency check without standing up a full pipeline.
- **Students and newcomers** learning what designability and self-consistency actually mean, with the caveats made explicit rather than hidden.
- **Anyone building in public** who wants a clean, shareable QC report for a design run.

It assumes you already have structures to compare. It does not assume a GPU, a cluster, or a particular pipeline.

---

## 4. Why self-consistency QC matters

A designed sequence is only useful if it actually folds into the shape it was designed for. **Self-consistency** is the standard computational proxy for this: take the designed sequence, predict its structure independently, and check whether that prediction matches the intended backbone. Strong agreement (low RMSD, high fold similarity, confident prediction) is a well-established *pre-screen* for experimental success — it is how method papers filter designs before committing to wet-lab work.

Getting this step right saves time and money: every design that fails self-consistency but gets ordered anyway is wasted synthesis and characterization. Getting it *honestly* right matters just as much — a tool that hides the ways self-consistency can mislead is worse than no tool, because it manufactures false confidence.

DesignCheck treats self-consistency as **meaningful but imperfect**, and is built around making the uncertainty visible rather than papering over it.

---

## 5. Main functionalities

- **Two-PDB or many-PDB upload** — compare a design against one refold, or against a whole batch of refolds.
- **Residue matching** by residue number, with a sequence-alignment fallback when numbering does not line up.
- **Geometry-first verdict** — Pass / Caution / Fail / Inconclusive, driven by structural agreement, with pLDDT kept advisory.
- **A full metric panel** — Cα RMSD, core (trimmed) RMSD, terminus-trimmed RMSD, TM-like (topology) score, coverage, pLDDT summary, and optional motif RMSD.
- **Best-of-N aggregation** — rank many refolds, report a designable rate, and find consensus deviation hotspots.
- **A plain-language diagnosis** of *why* a design fails (flexible termini vs. genuine internal disagreement).
- **ColabFold ZIP ingestion** with relaxed/unrelaxed de-duplication.
- **Exports** — per-residue CSV, ranking CSV, an optional superposed-structures PDB, and a self-contained **Markdown QC report**.
- **Optional 3D overlay** of design vs. refold when `py3Dmol` is installed.

---

## 6. Single-pair mode

Upload one designed backbone and **one** refold. DesignCheck gives you the detailed view:

- A **verdict banner** (Pass / Caution / Fail / Inconclusive) with the specific reasons.
- **Geometry cards**: Cα RMSD, TM-like score, core RMSD, terminus-trimmed RMSD, and coverage (with the fraction of residues within 2 Å).
- **Confidence cards**: mean and median pLDDT — clearly marked advisory.
- A **per-residue deviation plot** so you can see whether disagreement is a localized spike (often a mobile loop or terminus) or broadly distributed (a stronger sign the fold is wrong).
- A **per-residue table** with the residues that drive the RMSD flagged, plus motif membership if you supplied a motif.
- Downloads: per-residue CSV, superposed PDB, and a Markdown QC report.

This is the mode for looking closely at a single design.

---

## 7. Best-of-N multi-refold mode

This mirrors how *designability* is actually defined in the literature: design several sequences for one backbone, refold each, and judge the backbone by its **best** refold. Upload one backbone and **many** refolds (or a ColabFold ZIP), and DesignCheck presents a tabbed report:

- **Summary** — a best-of-N verdict, a **designable rate** (the fraction of refolds meeting scRMSD < 2 Å and pLDDT > 70), best-refold metrics, and a diagnosis panel. It is explicit that the *verdict* reflects the best refold while the *rate* reflects how many sequences worked — a Pass with a low rate means one good sequence among weaker ones.
- **Ranking** — every refold ranked (verdict, then RMSD, then TM-like score), with designable flags and a CSV; unanalysable files are listed separately with the reason.
- **Hotspots** — **consensus deviation hotspots**: residues that disagree across *many* refolds, ranked by how many refolds disagree (median-based, so a single wrong-fold refold cannot fake a hotspot), each flagged as **terminus** or **internal**, plus a plot.
- **QC report** — the downloadable Markdown report.
- **Inspect refold** — drill into any single refold with the full single-pair view.

Best-of-N is monomer-first: the longest chain of each refold is compared automatically, so you don't chain-pick N times.

---

## 8. ColabFold ZIP support

ColabFold hands you a `result.zip` containing five ranked models — often in **both** an Amber-*relaxed* and a raw *unrelaxed* copy — alongside MSA files, PAE/score JSONs, and PNG plots. Feeding every `.pdb` into a comparison would double-count each prediction.

DesignCheck handles this: it expands the ZIP, keeps the ranked `*_rank_00N_*.pdb` models, **de-duplicates relaxed/unrelaxed copies** (keeping the raw unrelaxed prediction, which is what self-consistency is normally scored on) and tells you how many duplicates it dropped. Non-structure contents (JSON, PNG, MSA) are ignored — it does **not** parse PAE. A malformed ZIP degrades gracefully to "nothing found" rather than crashing.

---

## 9. Metrics used

All geometry is computed on matched Cα atoms after optimal (Kabsch) superposition.

| Metric | What it measures | How to read it |
|---|---|---|
| **Cα RMSD** | Average Cα distance between design and refold after best-fit superposition | Lower is better. A common "good" bar is **≤ 2 Å**. Sensitive to a few flexible residues, so read it alongside the others. |
| **Core RMSD** | RMSD re-superposed on the best-fitting 90% of residues | A large drop from global RMSD means a few flexible residues — not a wrong fold. |
| **Terminus-trimmed RMSD** | RMSD after dropping the flexible residues at each chain end | Targets the terminal-flexibility confounder that routinely inflates RMSD. |
| **TM-like (topology) score** | Length-normalized fold similarity that down-weights outlier residues | **> 0.5 ≈ same fold.** More robust than RMSD to flexible/terminal regions. *This is the TM-score formula evaluated on the RMSD-optimal superposition — an approximation and a slight lower bound on true TM-align, hence "TM-like," not "TM-score."* |
| **Coverage** | Matched residues ÷ shorter chain length | Shown next to every score so a great RMSD over few residues can't masquerade as a great design. |
| **pLDDT** | The predictor's own per-residue confidence (parsed from the B-factor column) | **Advisory only** — a weak, topology-dependent discriminator. Reported as mean/median; it never forces a Fail on its own. |
| **Consensus hotspots** | Per-residue deviation aggregated across many refolds | Residues that disagree in ≥ half the refolds, flagged **terminus** (often benign) or **internal** (a real signal). |
| **Motif RMSD** *(optional)* | Cα RMSD over a residue selection you provide, superposed on that motif alone | For motif-scaffolding, the usual success bar is **< 1 Å** — stricter than the global bar. |

A useful sanity baseline: **natural proteins refold at ~0.9 Å scRMSD**, so a value near or below that is genuinely good, not just "acceptable."

---

## 10. What the verdicts mean

The verdict is **geometry-first**: structural agreement decides it, and pLDDT can only soften a Pass to Caution — it can never force a Fail on its own.

| Verdict | Meaning | Rough rule |
|---|---|---|
| ✅ **Pass** | The refold reproduces the design well. | RMSD ≤ 2.0 Å **and** TM-like ≥ 0.5 **and** coverage ≥ 80% (with pLDDT strong or unavailable). |
| ⚠️ **Caution** | Partial or ambiguous agreement — worth a closer look, not an automatic reject. | RMSD 2.0–4.0 Å, **or** TM-like 0.45–0.5, **or** coverage 50–80%, **or** geometry passes but pLDDT is only middling. |
| ❌ **Fail** | The refold genuinely disagrees with the design. | RMSD > 4.0 Å, **or** TM-like < 0.45, **or** coverage < 50%. |
| ❔ **Inconclusive** | The comparison itself can't be trusted. | Too few matched Cα atoms, or matched-region sequence identity < 50% (the two structures may not even be the same molecule). |

The **Inconclusive** verdict is a deliberate feature: DesignCheck would rather admit it cannot judge than hand you a confident-looking but meaningless number.

---

## 11. What problems it helps detect

- **Designs that simply don't refold** — the refold adopts a different fold (low TM-like score, high RMSD).
- **A few flexible residues masquerading as a bad design** — the global RMSD is inflated but core / terminus-trimmed RMSD is fine, and the deviation is localized.
- **Consensus problem regions** — a loop or segment that disagrees across many sequences, pointing at a genuinely hard-to-realize part of the backbone rather than a one-off bad sequence.
- **Sequence sensitivity** — some sequences refold and others don't for the same backbone (a Pass with a low designable rate), telling you to keep sampling.
- **Broken motifs** — the scaffold looks fine globally but the constrained functional site has drifted (motif RMSD > 1 Å).
- **Untrustworthy comparisons** — mismatched chains, truncated structures, or an experimental structure uploaded by mistake (B-factors > 100 are recognized as real crystallographic B-factors, not pLDDT, and the confidence is ignored).
- **Messy ColabFold dumps** — relaxed/unrelaxed duplicates that would otherwise skew a batch.

---

## 12. Limitations and caveats

DesignCheck is intentionally honest about what it can and cannot tell you.

- **Self-consistency is a proxy, not proof.** Agreement between a design and its refold is a *pre-screen* for experimental success, not a guarantee of it.
- **It is pairwise, aggregated best-of-N — not an experimental designability guarantee.** A Pass means "this refold reproduces the design," not "this protein will express, fold, and function."
- **pLDDT is weak.** Published benchmarks find confidence metrics are only weak-to-moderate discriminators of design success and are topology-dependent; misfolded designs can still score high pLDDT. DesignCheck treats it as advisory for exactly this reason.
- **Global RMSD is sensitive to flexible and terminal regions.** That is why core RMSD, terminus-trimmed RMSD, the TM-like score, and the per-residue view exist — read them together, not the single number alone.
- **The TM-like score is an approximation** of true TM-align (it uses the RMSD-optimal superposition, not the TM-score-maximizing one), so it is a slight lower bound. It is labeled "TM-like" precisely to avoid overclaiming.
- **Monomer-first.** It compares single chains; it does not do multimer interface analysis or interface PAE.
- **Thresholds are heuristics and are not portable across predictors** — the same numbers mean different things for single-sequence ESMFold vs. MSA-based AF2/ColabFold.

---

## 13. Example use case

You run RFdiffusion to generate a backbone, use ProteinMPNN to design eight sequences for it, and refold all eight with ColabFold. You download one `result.zip` per sequence.

1. Open DesignCheck, upload the designed backbone, and drop in the eight refolds (or the ColabFold ZIPs — it de-duplicates the relaxed/unrelaxed copies for you).
2. The **Summary** tab shows a best-of-N **Pass** with a **designable rate of, say, 3/8**, and a diagnosis: "Designable — the best sequence reproduces the backbone; high sequence sensitivity — keep sampling."
3. The **Hotspots** tab shows that residues 30–36 disagree in most refolds and flags them **internal** — a real loop problem, not terminal wobble — so you know which part of the backbone to reconsider.
4. You pick the top-ranked sequence, download the **Markdown QC report** for your notebook, and order only the designs that passed — skipping the five that didn't.

The whole triage takes a minute, on a laptop, and you can point to exactly why each decision was made.

---

## 14. What DesignCheck is *not*

To keep it honest and dependency-light, DesignCheck deliberately does **not**:

- **Fold or predict structures** — it does not run AlphaFold, ESMFold, or ColabFold. You bring the refolds.
- **Design sequences** — it does not run ProteinMPNN or any sequence designer.
- **Generate backbones** — it does not run RFdiffusion or any generator.
- **Dock or score binding** — no docking, no PyRosetta, no interface energetics.
- **Score binders/multimers via PAE/ipTM** — it is monomer-first and does not parse PAE.
- **Assess developability** — solubility, immunogenicity, and expression are out of scope.

It is a **comparison and triage tool** for structures that other tools produced. That narrow scope is the point: it stays fast, transparent, and easy to trust.

---

## 15. Suggested future roadmap

Deliberately incremental, and only where it adds real value:

- **Secondary-structure context** (e.g., DSSP) so hotspots can be labeled helix/sheet/loop — pending a lightweight dependency.
- **Folder-wide dashboard across many designs**, not just many refolds of one design.
- **True TM-align integration** as an optional backend for users who want the exact TM-score rather than the TM-like approximation.
- **Backbone-atom (N, Cα, C) motif RMSD** to match motif-scaffolding conventions exactly.
- **Interface / multimer support** (PAE, ipTM) for binder design — a separate, clearly-scoped mode rather than bolted onto the monomer path.
- **Richer exports** (per-run HTML report, shareable links).

Anything that would require running a folding model, a sequence designer, or a generator is intentionally out of scope — those remain the job of the tools upstream of DesignCheck.

---

*DesignCheck helps you decide whether a designed sequence refolds back into the intended backbone — and whether that comparison is trustworthy in the first place. It aims to be a careful, honest QC step in the design pipeline, not a replacement for the models around it.*
