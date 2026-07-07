# DesignCheck — Improvement Plan

Prioritized improvements to make DesignCheck more **useful** and **credible** as
a backbone-vs-refold self-consistency checker, grounded in targeted research on
how self-consistency QC is actually used in de novo protein design.

## Provenance & confidence

Findings come from a deep-research sweep (search → fetch → extract) over primary
sources. The adversarial **verification** vote could not run (the workflow hit a
session rate-limit mid-run), so every claim is **unverified-but-sourced** rather
than independently confirmed. I have cross-checked each against the original
`deep-research-report.md` and established literature and only acted on claims
that are (a) from primary sources and (b) mutually corroborated across ≥2
sources. Key sources:

- RFdiffusion manuscript (Baker Lab, 2022) — success = global bb-RMSD < 2 Å **AND** motif bb-RMSD < 1 Å **AND** AF2 pAE < 5.
- MotifBench (arXiv:2502.12479) — scaffold scRMSD ≤ 2.0 Å (Cα) **and** motif-RMSD ≤ 1.0 Å (backbone N, Cα, C); best-of-8 ProteinMPNN + ESMFold.
- Protpardelle (PNAS 2311500121) & arXiv:2409.06744 — standard designability = **scRMSD < 2 Å AND scTM > 0.5**; scTM+scRMSD+pLDDT is the QC *triad*, not one number.
- Korbeld et al., *Protein Science* 2026 (bioRxiv 2025.12.09) — refolding metrics are **sensitive to flexibility**; global scores unreliable for flexible/disordered regions.
- bioRxiv 2025.07.29.667290 — confidence metrics are **weak, topology-dependent discriminators** (ROC-AUC 0.66–0.73); misfolded designs can score pLDDT > 82; authors explicitly want **RMSD of refold vs. intended backbone** (i.e. exactly this tool).
- NAR Genomics lqag002 — 75% of *incorrect* AF2 monomer predictions still had pLDDT ≥ 70; ESMFold (single-seq) less accurate than AF2/AF3 (MSA), so RMSD thresholds are **not portable across predictors**.
- Zhang TM-score — `d0(L)=1.24·∛(L−15)−1.8`; length-normalized, **weights small errors more** → robust where global RMSD is oversensitive to flexible/terminal outliers.

## What the current app already does well

Two-PDB upload, monomer-first chain selection, residue matching (number →
sequence-alignment fallback), global Cα RMSD, coverage, per-residue deviation
plot + table, pLDDT summary (with 0–1 rescale), verdict engine, CSV exports,
synthetic examples, honest "not best-of-N" framing. The gaps below are about
matching the *standard metric set* and being honest about *what each number can
and cannot tell you*.

## Prioritized improvements

### ✅ Top 5 (implementing now)

**1. Add TM-score (scTM) alongside RMSD.** *(usefulness — highest value)*
The field standard is the **scRMSD + scTM** pair, not RMSD alone. TM-score is
length-normalized and down-weights local outliers, so it is exactly the metric
that survives the flexible/terminal-region sensitivity that inflates global
RMSD. Report it in the cards, CSV, and verdict with the canonical **> 0.5 =
same fold** boundary. *(Protpardelle, arXiv:2409.06744, MotifBench, Zhang)*

**2. Demote pLDDT to advisory; make the verdict geometry-first.** *(credibility — highest value)*
Current logic lets a low pLDDT drive CAUTION/FAIL. Research is emphatic that
pLDDT is a **weak, topology-dependent, and frequently misleading** discriminator
(misfolded designs score > 82; 75% of wrong predictions still ≥ 70). Geometry
(RMSD, TM-score, coverage) now drives PASS/CAUTION/FAIL; pLDDT can only *soften*
a pass to caution, **never force a FAIL alone**, and always carries the caveat.
*(bioRxiv 2025.07.29, Korbeld 2026, NAR Genomics)*

**3. Optional motif / constrained-site RMSD.** *(usefulness — motif-scaffolding)*
For motif-scaffolding designs, the criterion that matters is **motif RMSD < 1 Å**
(a distinct, stricter bar than global scRMSD < 2 Å). Add an optional residue-range
input; superpose on the motif and report its Cα RMSD against the 1 Å reference.
*(RFdiffusion, MotifBench)*

**4. Core (trimmed) RMSD + worst-deviation transparency.** *(credibility — RMSD honesty)*
Global RMSD "hides many sins" and is oversensitive to a few flexible residues.
Report a **core RMSD** (re-superposed on the best-fitting 90% of residues) and
**% of residues within 2 Å**, and surface which residues (usually termini/loops)
drive the deviation. Lets a user see *few-flexible-residues* vs *genuine
disagreement*. *(Korbeld 2026, RCSB, Carugo 2016)*

**5. "How to read this" caveats + honest framing panel.** *(credibility / workflow clarity)*
One concise panel that states the load-bearing caveats: pairwise self-consistency
is an **N=1 slice** of best-of-N designability; **pLDDT is a weak signal**;
**global RMSD is flexibility-sensitive** (read the per-residue plot / core RMSD /
TM-score); **thresholds are not portable across predictors** (single-seq ESMFold
vs MSA-based AF2/ColabFold). Plus a note that pLDDT in the B-factor column does
**not** correlate with flexibility. *(all of the above)*

### Deliberately deferred (out of scope — avoid overbuilding)

- **Interface PAE / ipTM / pAE ingestion** — needs JSON/PAE inputs and is
  binder/multimer-specific; breaks the clean two-PDB monomer-first contract.
- **Automated best-of-N** (running ProteinMPNN/ESMFold) — needs GPUs/models; the
  tool's whole point is to stay dependency-light. We *frame against* best-of-N
  instead of *doing* it.
- **Folder-wide batch dashboard** — valuable later; not a single-pair concern.
- **Full TM-align-style superposition optimization** — our TM-score is computed
  on the RMSD-optimal superposition and labeled as such (a slight lower bound);
  a bundled TM-align binary would add a heavy dependency for marginal gain.
- **3D structural overlay (py3Dmol)** — nice-to-have, not core to the verdict.
