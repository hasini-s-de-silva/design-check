# Is the pain point real? — A validation of the DesignCheck premise

**The question being tested:** after you design a protein (RFdiffusion / ProteinMPNN or similar), is there a real, painful, under-served gap in *checking whether the design actually worked* — i.e. whether the designed sequence refolds back into the intended backbone — before spending time and money in the lab?

**Short answer: yes, the pain point is valid — with honest caveats.** The self-consistency check is a genuinely standard, genuinely necessary pre-screen; the day-to-day way it is done is genuinely manual, fragmented, and easy to get wrong; and there is no widely-used, self-serve "upload structures, get a trustworthy verdict" utility aimed at the person who just wants an answer. The main things that *weaken* the pitch are (a) the step is a small amount of code for an experienced lab, (b) full pipelines increasingly bundle it, and (c) the metrics themselves have real, published limits. Those are addressed at the end.

---

## A note on how confident to be in this document

This was assembled from targeted web searches in **July 2026**. An adversarial multi-source verification pass was attempted but could not complete (an infrastructure rate limit), so the claims below are **sourced but not independently triple-checked**, and several "quotes" are drawn from search-result summaries rather than confirmed verbatim against the primary text. Treat the GitHub-issue and forum specifics as **directional evidence to confirm at the source before quoting publicly**, and the peer-reviewed papers as solid. Where a claim is load-bearing, the link is given so it can be checked.

---

## 1. What the check actually is (the thing everyone agrees on)

De novo design is a pipeline, and the last stage before the lab is a filter:

```
generate backbone (RFdiffusion/…) → design sequence (ProteinMPNN/…) → refold sequence (AF2/ColabFold/ESMFold) → FILTER
```

The filter is the **self-consistency check** — also called "fold-back," "AF2 filtering," or the "designability" test. You take the sequence you designed, predict its structure with an *independent* model, and measure how far that prediction lands from the backbone you intended. The logic is that the generator and the sequence designer share assumptions, so a design can look good by its own internal score yet fail when a neutral predictor is asked "does this sequence actually make this shape?" ([Ranomics](https://www.ranomics.com/colabfold-batch-triage-binder-designs); [self-consistency methodology, arXiv](https://arxiv.org/pdf/2301.12485))

The canonical recipe, as used in method papers:

- For each backbone, design **~8 sequences** with ProteinMPNN, refold each, and take **scRMSD = the smallest Cα RMSD** between the intended backbone and the 8 refolds. A backbone is "designable" if **scRMSD < 2 Å** and **pLDDT > 70** (ESMFold) or **> 80** (AlphaFold2). Designability is then the *fraction* of backbones for which at least one sequence clears the bar. ([sparse-denoising / self-consistency papers](https://www.nature.com/articles/s42256-025-01100-z))
- scRMSD is computed by **global Cα superposition**, with the threshold usually **1.5–2 Å**. ([Korbeld et al., *Limitations of the refolding pipeline*, bioRxiv 2025 / Protein Science 2026](https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full))
- For binders, the filter grows to a **multi-axis** rule: monomer pLDDT, complex pLDDT, i_pTM, i_pAE, RMSD-to-design, and often Rosetta ΔΔG. ([Ranomics binder triage](https://www.ranomics.com/colabfold-batch-triage-binder-designs))

So the metric and the threshold are not the hard part. **The mechanics of collecting them are.**

---

## 2. What doing it *without* a dedicated tool actually looks like

Reconstructed from method papers, deployment guides, and issue threads, the by-hand process is roughly:

1. Run the generator; get backbones (RFdiffusion emits bare **poly-glycine** PDBs — no sequence yet). ([RFdiffusion issue #32](https://github.com/RosettaCommons/RFdiffusion/issues/32))
2. Run ProteinMPNN to design N sequences per backbone.
3. Refold every sequence with ColabFold/AF2 or ESMFold — a batch of tens to thousands of predictions, each producing its own folder of PDBs and JSONs.
4. For each refold, **parse pLDDT out of the B-factor column**, superimpose the prediction onto the intended backbone, and compute Cα RMSD — typically in a one-off Python/Biopython/PyMOL script, or by shelling out to a **TM-align / US-align** binary for TM-score. Papers state outright that "TM-scores and Cα RMSDs between design and target structure are determined using TM-align" and figures are made in PyMOL. ([J. Transl. Med. review, 2026](https://link.springer.com/article/10.1186/s12967-026-07784-0))
5. Collate everything into a CSV or notebook, pick thresholds, and rank.

Every one of those steps is a place to write glue code, and every lab writes its own. The clearest single piece of evidence that this is a real seam, not a hypothetical one, is that **the official RFdiffusion Colab calls a helper script — `colabdesign/rf/designability_test.py` — that a user setting up the workflow locally reported "doesn't seem to exist in either the RFdiffusion repo or the colabdesign/rf repo,"** and asked for it to be added so the paper's workflow could be reproduced. ([RFdiffusion issue #32, "Integration of ProteinMPNN & AF2 filtering"](https://github.com/RosettaCommons/RFdiffusion/issues/32)) The exact "run ProteinMPNN + AF2 filtering on all candidates" step is the one that was missing and had to be requested.

---

## 3. How hard it is, and the mistakes people actually make

The step is "easy" only if you already know the traps. The documented ones:

- **pLDDT lives in the B-factor column.** Predictors repurpose the B-factor field for confidence, where *higher = better* — the opposite of a real crystallographic B-factor, where *lower = better*. Tools that expect real B-factors (e.g. Phenix) silently misread it. ([EBI ColabFold outputs](https://www.ebi.ac.uk/training/online/courses/alphafold/advanced-modeling-and-applications-of-predicted-protein-structures/customising-alphafold-structure-predictions/outputs-from-colabfold/))
- **Scale confusion.** pLDDT is nominally **0–100**, but some outputs (notably ESMFold via the ESM Atlas) come on a **0–1** scale, so a threshold of ">70" silently rejects everything if you forget to rescale.
- **pLDDT is not flexibility.** There is essentially **no correlation between pLDDT and crystallographic B-factors**, so treating a low-pLDDT region as "the flexible bit" is unsound. ([Crystals 2023, MDPI](https://www.mdpi.com/2073-4352/13/11/1560))
- **Global RMSD is fragile.** A single mobile loop or a disordered terminus inflates a global Cα RMSD even when the core is right; scRMSD "can be critically influenced by the folding model and the choice of settings." ([Korbeld et al.](https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full))
- **Chain / residue mismatch.** Superposition needs an unambiguous residue correspondence; missing residues, renumbering, or truncation between the design and the refold silently corrupt the RMSD.
- **Best-of-N vs. single-sequence.** "Designability" in the literature is a **best-of-8** statement about a *backbone*; a single design/refold pair is a narrower claim, and conflating them over- or under-states the result.
- **Threshold soup.** Even the "standard" thresholds are not standard — a review notes **pLDDT cutoffs ranging from 70 to 90 across studies**, and scRMSD from 1.5 to 2 Å. ([Korbeld et al.](https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full))

None of these are exotic. They are exactly the kind of thing a first-time or occasional user gets wrong, and exactly the kind of thing a purpose-built checker can handle defensively.

---

## 4. Direct evidence that practitioners feel the friction

- **The missing script.** RFdiffusion issue #32 is the cleanest signal: the reproducible filtering step was not in the repos, and a user had to ask for it. The workflow "only outputs poly-glycine PDBs" and "needs to run ProteinMPNN and AF2 filtering on all candidate solutions" — stated as the gap. ([issue #32](https://github.com/RosettaCommons/RFdiffusion/issues/32))
- **Someone sells it as a service.** Ranomics offers a **"ColabFold Batch Triage for RFdiffusion and BindCraft Designs"** — i.e. a company found the manual triage painful and repetitive enough to package it as a paid service rather than a self-serve tool. ([Ranomics](https://www.ranomics.com/colabfold-batch-triage-binder-designs))
- **A cottage industry of setup guides.** Multiple independent step-by-step tutorials exist just to *deploy the pipeline* (BindCraft on RunPod, RFdiffusion binder pipeline on Vultr, etc.), which is itself evidence that standing up the design-and-filter loop is non-trivial. ([RunPod/BindCraft guide](https://yarrowmadrona.medium.com/automating-and-runningbindcraft-installation-on-runpod-part-i-4e6d00091285); [Vultr RFdiffusion guide](https://yarrowmadrona.medium.com/easy-installation-and-run-for-denovo-protein-binder-design-pipeline-on-vultr-cloud-rfdiffusion-a1f93aab8619))
- **The literature treats it as the routine pre-screen.** "Structure and sequence prediction models have been applied to assess design quality prior to experimental testing to save time and resources." ([bioRxiv 2025.07.29, zero-shot prediction of design success](https://www.biorxiv.org/content/10.1101/2025.07.29.667290v2.full))

Caveat on this section: the strongest *quote-level* evidence I could confirm is issue #32 and the Ranomics service. I could **not**, in this pass, pull specific verbatim Reddit / Biostars / Rosetta-forum threads — the searches surfaced papers and vendor pages rather than forum posts. Before using forum quotes publicly, they should be found and cited directly. The absence in this pass is a search limitation, not evidence that such threads don't exist (the project's earlier research pass did cite a Reddit r/ProteinDesign thread recommending "predict it back with AlphaFold and filter by RMSD," and RFdiffusion issues #88 and #423 on interpreting interface PAE / RMSD).

---

## 5. Existing tools, and why they don't close the gap for "just give me a verdict"

| Tool / approach | What it does | Why it doesn't fully solve the gap |
|---|---|---|
| **BindCraft** ([repo](https://github.com/martinpacesa/BindCraft)) | End-to-end binder design with AF2-Multimer + ProteinMPNN + PyRosetta, filtering on pLDDT / i_pTM / i_pAE / Rosetta | Heavyweight, **binder-specific**, needs PyRosetta + GPU + cloud setup; it *proves the need for filtering* but is not a lightweight monomer QC. Its own docs caution "**none of the current computational metrics are predictive of affinity**." |
| **ColabDesign / `designability_test.py`** | The notebook helper that runs the fold-back filter | Notebook-centric; the helper was **literally missing/hard to find** (issue #32). Not an upload-and-go utility. |
| **TM-align / US-align** | Compute TM-score + RMSD between two structures | CLI binaries: no pLDDT parsing, no coverage/hotspot logic, no verdict, no batch UX. You still write the wrapper. |
| **Benchmark repos** (insilico_design_pipeline, etc.) | Batch designability for *evaluating models* | Built for benchmarking generators, not day-to-day triage of your own designs; assume folder layouts and extra models. |
| **Pipeline frameworks** (ProteinDJ, Rosetta workflows) | Systematize the whole design→filter loop | Cluster-oriented, heavy to install; overkill for "I have two PDBs and a question." |
| **Commercial platforms** (OpenProtein, Ranomics triage) | Managed design/eval, or a paid triage service | Not free, not self-serve, or not focused on the single self-consistency question. |
| **Structure-comparison servers** (RCSB pairwise, FoldSeek, DALI) | General structure alignment/search | Not designed around the design-vs-refold self-consistency framing; no pLDDT, no designability verdict. |

The consistent shape of the gap: the comparison logic lives **inside big pipelines, benchmark code, or a paid service**, or as **raw CLI primitives** you have to assemble. There is no obvious, trusted, lightweight thing that says *"upload the intended backbone and the refold(s), and I'll tell you honestly whether it worked and whether the comparison is even trustworthy."*

---

## 6. Is the check itself even worth trusting? (the honest limits)

This matters because a QC tool is only as credible as the metric it reports. The literature is candid:

- Self-consistency / confidence metrics are **moderate, not decisive, discriminators**. A 2025 evaluation found "all predictive models demonstrated moderate ability to discriminate experimental successes from failures," and — bluntly — **"many failed designs have better confidence metrics than successful designs."** ([bioRxiv 2025.07.29](https://www.biorxiv.org/content/10.1101/2025.07.29.667290v2.full))
- A large share of real failures are **not** structural. In that study **~65% of failures were due to insolubility and aggregation**, which a fold-back check cannot see. So passing self-consistency is necessary-ish, not sufficient.
- Refolding metrics are **sensitive to flexibility** and their thresholds are **not portable** across predictors. ([Korbeld et al., *Limitations of the refolding pipeline*](https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full))

The correct reading is not "self-consistency is useless" — every method paper still uses it as the gate — but "self-consistency is a **useful, cheap pre-screen that must be reported honestly, with its caveats visible.**" That is arguably *more* reason for a purpose-built tool, not less: the danger of the scattered-script status quo is precisely that it hides these caveats behind a single number.

---

## 7. So where is the gap, and who feels it?

**The gap is real for a specific, sizeable audience:**

- Individual designers and **smaller / newer labs** using the open RFdiffusion + ProteinMPNN + ColabFold/ESMFold stack **without** a bundled industrial pipeline.
- **Newcomers and cross-over researchers** who can run the models but hit the pLDDT-scale / superposition / threshold traps.
- Anyone doing **monomer** self-consistency, where the binder-focused heavyweight tools are overkill.
- People who want a **shareable, honest artifact** ("here's the verdict and why") rather than a private notebook.

**The gap is weaker for:**

- Large, established design labs that already have battle-tested internal scripts.
- Binder campaigns already committed to BindCraft-class pipelines that bundle filtering.
- Anyone who needs the parts self-consistency *can't* judge (solubility, expression, affinity) — a different problem.

---

## 8. Bottom line

The premise holds up: **checking "did the design actually fold back into what I intended?" is the first, routine, and genuinely necessary question, it is currently answered with fragmented manual tooling, and there is no clean self-serve utility that just answers it honestly.** The most defensible framing of the product is the modest one — *not* "a designability platform," but "a fast, trustworthy self-consistency checker that also tells you when the comparison itself can't be trusted." The honest positioning is a strength here, because the metric's own limits are exactly what the scattered-scripts approach tends to bury.

The two things that would most strengthen this case beyond the current evidence: (1) **direct, quotable forum/GitHub threads** of practitioners asking for exactly this (findable, but not captured verbatim in this pass), and (2) **one real, end-to-end demonstration** on a public design whose downstream outcome is known — turning "a tool that labels its own examples correctly" into "a tool shown to work on a real case."

---

## Sources

- RFdiffusion issue #32 — *Integration of ProteinMPNN & AF2 filtering* (the missing `designability_test.py`): https://github.com/RosettaCommons/RFdiffusion/issues/32
- Ranomics — *ColabFold Batch Triage for RFdiffusion and BindCraft Designs*: https://www.ranomics.com/colabfold-batch-triage-binder-designs
- Korbeld et al. — *Limitations of the refolding pipeline for de novo protein design* (bioRxiv 2025 / Protein Science 2026): https://www.biorxiv.org/content/10.64898/2025.12.09.693122v1.full
- *Evaluating zero-shot prediction of protein design success by AlphaFold, ESMFold, and ProteinMPNN* (bioRxiv 2025.07.29): https://www.biorxiv.org/content/10.1101/2025.07.29.667290v2.full
- BindCraft repository and wiki: https://github.com/martinpacesa/BindCraft
- EBI/AlphaFold training — *Outputs from ColabFold* (pLDDT in B-factor): https://www.ebi.ac.uk/training/online/courses/alphafold/advanced-modeling-and-applications-of-predicted-protein-structures/customising-alphafold-structure-predictions/outputs-from-colabfold/
- *pLDDT values are unrelated to globular protein local flexibility* (Crystals 2023): https://www.mdpi.com/2073-4352/13/11/1560
- *Efficient protein structure generation with sparse denoising models* (Nat. Mach. Intell. 2025 — designability definition): https://www.nature.com/articles/s42256-025-01100-z
- *De novo protein design: a transformative frontier in clinical protein applications* (J. Transl. Med. 2026 — TM-align/PyMOL in the standard workflow): https://link.springer.com/article/10.1186/s12967-026-07784-0
- Deployment guides (evidence of setup burden): https://yarrowmadrona.medium.com/automating-and-runningbindcraft-installation-on-runpod-part-i-4e6d00091285 ; https://yarrowmadrona.medium.com/easy-installation-and-run-for-denovo-protein-binder-design-pipeline-on-vultr-cloud-rfdiffusion-a1f93aab8619

*Prior in-repo research (`deep-research-report.md`) additionally cited RFdiffusion issues #88 and #423 and a Reddit r/ProteinDesign thread on "predict it back with AF and filter by RMSD"; those corroborate section 4 and are worth re-confirming at the source for public use.*
