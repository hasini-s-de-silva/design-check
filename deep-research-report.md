# DesignCheck viability in de novo protein design

## Executive summary

A small self-consistency checker is a **real pain point** and a **good one-evening MVP** for the current de novo protein design workflow. Across recent papers and tool ecosystems, the dominant workflow is now: generate a backbone, design one or more sequences for it, refold those sequences with a structure predictor, and then filter the resulting designs by whether the refolded structure agrees with the intended backbone. Recent reviews describe this refolding-and-filtering stage as a standard requirement for generating experimentally viable designs, and recent method papers still evaluate models with self-consistency metrics such as scRMSD, scTM, pLDDT, pTM, and PAE. citeturn31view2turn18view1turn21view2turn31view1

The pain is not that these metrics are unknown. The pain is that they are still scattered across notebooks, hidden helper scripts, PyMOL sessions, TM-align binaries, GitHub issues, and lab-specific pipelines. Public community evidence shows practitioners repeatedly asking for missing designability scripts, clarification of interface PAE metrics, help troubleshooting unexpectedly high scRMSD, and best practices for interpreting RMSD and AlphaFold scores after RFdiffusion and ProteinMPNN. That is strong evidence that this step is important, frequent, and still awkward in practice. citeturn12view0turn6view1turn5view1turn5view2turn16search0

The opportunity is also clear from the competitive landscape. There are end-to-end pipelines such as BindCraft, ColabDesign notebooks, and benchmark repositories that include self-consistency analysis, but they are either binder-specific, heavyweight, GPU-centric, benchmark-oriented, or insufficiently discoverable for a user who simply wants to upload two PDBs and get an honest verdict. There is still a gap for a **single-purpose, low-friction, monomer-first QC tool**. citeturn33view2turn12view2turn33view1turn15view0turn12view1

For the exact MVP you described, the right framing is important. What you are building is **not** a full “designability platform” in the literature sense, because papers often define designability at the **backbone level** by sampling multiple ProteinMPNN sequences and taking the best refold among them. Your one-evening MVP is instead a **single-pair self-consistency checker**: given one designed backbone and one refolded prediction, does the refold reproduce the design well enough to proceed? That narrower claim is still useful, credible, and easy to demo. citeturn21view2turn3search4

The technical feasibility is excellent. A robust Streamlit MVP can be built without GPUs or external compute if it accepts two PDB files and computes: matched-residue coverage, Cα RMSD after optimal superposition, per-residue Cα deviation, mean/median pLDDT parsed from B-factors, and a pass/caution/fail verdict. The safest implementation uses Biotite or Biopython for parsing and superposition, plus a small amount of sequence-based residue matching for numbering mismatches. citeturn19search1turn19search9turn19search0turn19search2

The go/no-go recommendation is **go**. The MVP is worth building publicly, provided you keep the scope disciplined: monomer-first, two-PDB input, chain selection, residue matching, RMSD, per-residue deviation, pLDDT summary, CSV export, and a clearly caveated verdict. If you try to add interface PAE, folder-wide dashboards, or automated AlphaFold execution on night one, you risk making it worse rather than better. citeturn31view2turn26search2turn26search0

## Why this is a real pain point

Recent de novo design workflows are explicitly modular. A 2025 *Nature Machine Intelligence* paper describes current protein design as a sequential pipeline in which backbone generation is followed by sequence design, after which many backbone–sequence pairs must be computationally screened because there is no guarantee they will express, fold, or function as intended. The same paper states that successful designs are typically those whose refolded structures both match the initial design and score well on predictor confidence metrics, specifically pLDDT and pAE, with consistency commonly measured by scRMSD. citeturn31view2

That description matches the practical workflow around RFdiffusion. In the RFdiffusion paper, the authors explicitly state that they use ProteinMPNN to design sequences for generated backbones, usually sampling eight sequences per design, and then use AF2 and ESMFold to check whether those designs are recapitulated with high confidence. They also define in silico success for binder-style settings using thresholds such as monomer pLDDT, interaction pAE, and RMSD to the design model. citeturn21view2turn21view3

The same pattern appears across newer generative-protein papers. A 2025 *Bioinformatics* paper on CoFlow says consistency is measured by scRMSD between the generated backbone and the structure predicted from the generated sequence by AlphaFold2, and it uses scRMSD < 2 Å as the consistency threshold for generated proteins. A 2024 protein-generation paper likewise notes that agreement between a designed structure and the refolded structure is typically scored with scRMSD or scTM on Cα atoms. citeturn31view1turn4search7

So the scientific importance of the problem is not in doubt. The product question is whether practitioners still feel the friction. Publicly, the answer is yes. In April 2023, a user on the RFdiffusion GitHub asked for the missing local script that would reproduce the full workflow, explaining that RFdiffusion outputs only poly-glycine PDBs and that they still needed to run ProteinMPNN plus AF2 filtering on all candidates; they specifically referenced a `designability_test.py` script used by the Colab workflow but absent from the repos they were using. That is almost exactly the gap your MVP addresses. citeturn12view0

The same pattern appears in more recent issue threads. In July 2023, an RFdiffusion user asked how to interpret `pae_interaction` versus other PAE-like scores because they were trying to filter designs with a target threshold but were unsure which metric corresponded to the interface they cared about. In December 2025, a LigandMPNN user described an RFdiffusion2 → LigandMPNN → AlphaFold3 workflow, reported a global scRMSD of about 3.22 Å and severe active-site distortion, and asked whether they were missing a setting or whether the sequence simply was not foldable. In November 2025, another RFdiffusion user reported much worse RMSD and interface PAE for hotspot-constrained binder runs and asked for best-practice guidance to achieve more consistent results. These are not abstract complaints; they are exactly the kind of post-generation evaluation bottlenecks that a narrow checker can reduce. citeturn6view1turn5view1turn5view2

Community discussion outside GitHub points the same way. In a Reddit thread on interface design with ProteinMPNN, one responder recommended refolding the designed dimer with AlphaFold-Multimer and using RMSD and pLDDT against the original dimer as a baseline sanity check, while another user explicitly asked whether the designer had tried predicting the structure back with AlphaFold and filtering by RMSD. That is a public, practitioner-to-practitioner recommendation for exactly the workflow your app would streamline. citeturn16search0

There is also a broader product signal. OpenProtein markets a “complete protein engineering workflow” that includes design, evaluation, and optimisation, and MIT News reported in April 2026 that the company was already serving pharmaceutical and biotech companies with a no-code platform for protein engineering tools. That does not prove demand for a standalone DesignCheck product on its own, but it does support the wider thesis that protein designers want workflow tooling, not only generative models. citeturn34search1turn34search4

```mermaid
flowchart LR
    A[RFdiffusion backbone] --> B[ProteinMPNN sequence design]
    B --> C[AF2 ESMFold ColabFold refold]
    C --> D[DesignCheck]
    D --> E[RMSD]
    D --> F[Per-residue deviation]
    D --> G[pLDDT summary]
    D --> H[Pass caution fail verdict]
```

## Current workflows and the metrics people actually use

In practice, self-consistency is usually assessed with a small set of metrics used together rather than separately. Reviews and method papers repeatedly treat **agreement** between the design and the refold as one dimension of quality, and **predictor confidence** as another. The common pattern is therefore “low structural deviation, high model confidence”. For monomers, recent literature frequently cites scRMSD < 2 Å plus pLDDT > 80 for AlphaFold2 or > 70 for ESMFold as a common success rule of thumb. For multimers and binders, users also look at pTM, ipTM, and interface-oriented PAE or i_pAE. citeturn31view2turn17search2turn26search3turn9search1

What makes the workflow feel ad hoc is not the metrics themselves but the mechanics of collecting them. A typical lab path is: generate a backbone, run ProteinMPNN, refold one or more sequences with AF2 or ESMFold, open the structures in PyMOL or ChimeraX, superimpose them, inspect pLDDT from the B-factor column, maybe compute TM-score with an external binary, and then write one more CSV or notebook to rank everything. The RFdiffusion issue requesting a missing designability script, together with the repeated community advice to “predict it back with AF and filter by RMSD”, is strong evidence that this step is still frequently manual or semi-manual. citeturn12view0turn16search0

| Metric | What it measures | Typical threshold in design workflows | Cost inside a checker | Usual inputs | Common tools and libraries |
|---|---|---|---|---|---|
| **Cα RMSD / scRMSD** | Average distance between matched, superimposed atoms; in design papers, usually agreement between designed backbone and refolded backbone | Often **< 2 Å** for a strong pass; binder papers sometimes use tighter monomer RMSD cut-offs | Very low | Two coordinate sets with matched residues, usually PDB/mmCIF | Biotite `superimpose` and `rmsd`, Biopython `Superimposer`, MDAnalysis RMSD, PyMOL `align`/`super` citeturn31view2turn31view1turn19search1turn19search9turn19search0turn19search2turn20search2turn20search4 |
| **TM-score / scTM** | Length-normalised global fold similarity; less sensitive than RMSD to local outliers | **> 0.5** often taken as “same fold”; some motif tasks use higher thresholds such as > 0.8 | Low to moderate if using TM-align or US-align | Two structures; residue correspondence may be sequence-independent | TM-align, TM-score, RCSB pairwise alignment tools citeturn29search0turn29search2turn19search11turn19search3turn19search15 |
| **pLDDT** | Predictor confidence in local structure | AF2/ColabFold: high confidence usually **> 80**; ESMFold-based design screens often use **> 70** | None if parsed from output | PDB/mmCIF B-factors or predictor JSON/pkl | AlphaFold, ColabFold, ESMFold; parse from B-factor field | citeturn26search2turn25search1turn31view2turn28view0turn0search3 |
| **pTM** | Predicted global fold accuracy for a whole complex or, in some workflows, a global plausibility signal | Around **0.5** is an important qualitative boundary, but it is weaker than direct RMSD for your use case | None if read from model output | Predictor JSON / summary files | AlphaFold-Multimer, ESMFold internal outputs | citeturn9search1turn26search3turn8view1 |
| **PAE** | Confidence in the relative placement of residue pairs or domains | Lower is better; interface rules of thumb often use **< 10 Å** for important interface blocks | None if parsed | PAE JSON or full-data JSON | AlphaFold, AlphaFold Server, ColabFold, custom scripts | citeturn26search0turn9search10turn6view1turn21view2 |
| **ipTM / interface pAE / i_pAE** | Confidence in multimer interfaces | Used mostly for binders and complexes; thresholds depend heavily on workflow | None if parsed | AlphaFold-Multimer outputs plus chain identities | AlphaFold-Multimer, BindCraft, custom interface scripts | citeturn9search1turn26search3turn13search9turn6view1 |

For your MVP, the most important distinction is between **benchmark-style designability** and **pairwise QC**. In literature, designability is often computed by generating multiple candidate sequences for each backbone and then taking the best refolded result. Your app will be more modest and more honest if it says: *for this specific sequence–structure pair, how self-consistent is the design?* That is already useful to practitioners, and it avoids pretending to solve the full backbone-level benchmarking problem. citeturn21view2turn3search4

It is also worth being explicit that self-consistency is meaningful but imperfect. Recent work has warned that refolding metrics, especially global scRMSD, can be sensitive to flexibility and disordered regions, so a high RMSD is not always equivalent to “bad design” if the disagreement is concentrated in mobile parts. That is not a reason not to build DesignCheck; it is a reason to make the tool transparent by showing per-residue deviations and matched-residue coverage rather than only a single number. citeturn10search3turn14search11

## Existing tools and where the gap still is

There are already projects that touch this step, but they do not eliminate the niche for a focused, lightweight checker.

| Project | What it automates | Status and maintenance | Why it does not fully solve your pain point |
|---|---|---|---|
| **ColabDesign** | Protein design notebooks; RFdiffusion and AF-based workflows; community notebook ecosystem | Public repo with **921 stars**, **229 forks**, **1,244 commits**, latest release shown as **5 April 2025**; points users to Discord for support. citeturn33view1turn24search0 | Powerful, but notebook-centric. Public evidence shows discoverability gaps around the RFdiffusion `designability_test.py` helper and reproducing local filtering steps. It is not a simple upload-two-PDBs QC app. citeturn12view0turn14search3 |
| **ColabFold** | Structure prediction, pLDDT plots, ranked outputs, PAE plots | Public repo with **2.8k stars**, **732 forks**, **1,474 commits**, large issue volume. citeturn33view0 | Excellent for *producing* refolds, but it does not natively compare a designed backbone against a refolded prediction and give an interpretable self-consistency verdict. It exposes outputs; it does not solve the comparison UX. citeturn9search2turn0search3 |
| **BindCraft** | End-to-end binder design using AF2, ProteinMPNN, PyRosetta, filtering and ranking | Active repo with **1.2k stars**, **261 forks**, latest release **17 April 2026**; extensive wiki and troubleshooting advice. citeturn13search0turn33view2turn13search2 | Strong evidence the need is real, because it automates a large chunk of validation. But it is binder-specific, much heavier than your MVP, depends on broader pipeline setup, and is not aimed at monomer-first two-file QC. citeturn12view2turn13search0turn13search9 |
| **aqlaboratory/insilico_design_pipeline** | Benchmark-style evaluation of structure generators, including designability via self-consistency | Public repo with **31 stars**, **4 commits**, **no releases**. citeturn15view0 | This is a benchmarking pipeline, not a product for day-to-day design triage. It assumes folder structures, additional models, and benchmark workflows; it is not a polished practitioner-facing checker. citeturn15view0 |
| **Zenodo ColabFold multimer analysis script** | Batch extraction of contacts, pAE, pLDDT and interface statistics from ColabFold multimer outputs | Small script published in **August 2023**, with modest download counts. citeturn30view0 | Useful proof that users keep building narrow analysis helpers. But it is multimer-contact specific and not a general self-consistency checker for designed backbones versus refolds. citeturn30view0 |
| **BinderDiffuser** | Example end-to-end RFdiffusion → ProteinMPNN → AF2 validation pipeline with self-consistency metrics | Public but extremely early-stage; the repo page currently shows **0 stars** and **no releases**. citeturn12view1 | It proves the concept, but not the product gap. It is an example pipeline rather than a trusted, well-adopted utility that practitioners already rely on. citeturn12view1 |

The most telling evidence here is negative evidence: even in ecosystems that clearly know this validation step matters, the comparison logic still tends to live inside full pipelines, benchmark code, or hidden helper scripts rather than in a clean standalone utility. Public issues asking for missing designability scripts and metric explanations reinforce that the interface to this step is still poor. citeturn12view0turn6view1

That makes your proposed MVP viable precisely because it is **smaller** than the existing tools. You do not need to beat BindCraft or ColabDesign. You need to beat the experience of “open two PDBs, write a notebook, parse B-factors, run a superposition, and eyeball whether this is fine”.

## Technical feasibility for a one-evening MVP

Technically, this is very feasible as a monomer-first Streamlit app. The core operations are old and stable: parse two PDBs, identify corresponding residues, superimpose matched Cα atoms, compute RMSD, compute per-residue distances, and extract pLDDT from B-factors if present. Biotite and Biopython both expose the necessary superposition primitives; MDAnalysis can also do the RMSD calculation, and PyMOL remains a common manual fallback. citeturn19search1turn19search9turn19search0turn19search2turn20search2

```mermaid
flowchart TD
    A[Designed backbone PDB] --> C[Residue matching layer]
    B[Refolded PDB] --> C
    C --> D[Matched C-alpha pairs]
    C --> E[Sequence and coverage report]
    B --> F[pLDDT parser from B-factor]
    C --> G[Global superposition]
    G --> H[RMSD]
    G --> I[Per-residue deviation]
    F --> J[Confidence summary]
    H --> K[Verdict engine]
    I --> K
    J --> K
    K --> L[UI cards]
    I --> M[CSV export]
```

The important engineering work is not the maths. It is the **edge-case handling**.

A good minimal set of heuristics would be:

1. **Default to monomer-first.** If either file contains more than one chain, ask the user to choose the chain to compare, or auto-select the longest protein chain with a clear warning. Do not attempt full multimer matching on night one; that is where chain mapping, interface metrics, and PAE logic become much messier. This is aligned with the fact that pTM/ipTM and interface PAE are separate, multimer-specific confidence concepts in AlphaFold-Multimer. citeturn26search3turn9search1

2. **Match residues by index when possible, by sequence alignment when necessary.** A fast path should use chain plus residue order if the extracted amino-acid sequences are identical and lengths match. If they do not, fall back to a global sequence alignment of the residues present in the structures, and only compare aligned positions with Cα atoms in both structures. This matters because superposition functions require an unambiguous atom correspondence and do not work automatically when the structures have different lengths or missing residues. citeturn19search13turn19search1turn19search0

3. **Report matched coverage explicitly.** A design that gives RMSD 0.9 Å over 42 matched residues out of 120 is not equivalent to a design that gives RMSD 0.9 Å over all 120 residues. Because missing loops and truncations are common in predictions and PDB exports, coverage should sit next to the score in the main UI. This is an inference from the correspondence constraints in superposition tooling and from the importance of whole-backbone agreement in design literature. citeturn19search13turn31view2

4. **Parse pLDDT defensively.** For AlphaFold and ColabFold outputs, pLDDT is stored in the B-factor field of the PDB. ColabFold documentation and EMBL-EBI training both say this explicitly. The ESMFold repository also shows loading `b_factor` from the output PDB and interpreting its mean as pLDDT. citeturn0search3turn33view0turn28view0

5. **Handle B-factor oddities gracefully.** A few ecosystem reports note confusion around pLDDT values in downloaded ESMFold/Atlas PDBs, so a practical heuristic is: if the non-zero B-factors all fall between 0 and 1.5, rescale them to 0–100 and label the operation in the UI as a heuristic. That is a defensive compatibility choice, not a claim about the canonical format. citeturn27search1turn27search11

6. **Treat confidence as optional, not mandatory.** If the refolded file lacks usable B-factors, the app should still compute RMSD and per-residue deviation, while labelling pLDDT as unavailable. AlphaFold Server and related workflows may also provide JSON confidence files, but your MVP does not need them if two-PDB input is the priority. citeturn9search10turn26search6

There are also predictable failure modes you should surface rather than hide. If the residue sequences differ too much, say that the structures may not be directly comparable. If matched coverage is too low, classify the verdict as “inconclusive” rather than “pass”. If the file names or B-factors suggest that the user uploaded an experimental structure rather than a predictor output, do not pretend the pLDDT summary is meaningful. A non-lousy tool is one that admits ambiguity early.

## Recommended MVP and implementation plan

The MVP feature set that is most likely to feel genuinely useful is narrower than the full research wish list.

The **required outputs** should be:

- a top card with **Cα RMSD**, **matched residues**, **coverage**, **mean pLDDT**, **median pLDDT**, and a **pass/caution/fail** label;
- a **per-residue deviation plot** after global superposition;
- a small **residue table** with residue number, residue type, Cα deviation, and pLDDT where available;
- a **downloadable CSV** of the residue table;
- one or two **bundled example pairs** so the demo never depends on the user’s own files. citeturn31view2turn26search2

The MVP should **not** require TM-score on day one, but TM-score is the best near-term extra metric because it complements RMSD nicely and is widely used in the literature. Likewise, **PAE interface scoring** is the best next extension if you want a follow-up build-in-public post, but it should wait until after the monomer UX is stable. citeturn29search0turn6view1turn30view0

A defensible first-pass verdict engine would look like this:

| Verdict | Suggested rule | Rationale |
|---|---|---|
| **Pass** | RMSD ≤ **2.0 Å** and matched coverage ≥ **80%** and mean pLDDT ≥ **80** for AF2/ColabFold, or ≥ **70** for ESMFold | Tracks common literature thresholds and predictor-specific confidence rules of thumb. citeturn31view2turn17search2 |
| **Caution** | RMSD between **2.0 and 4.0 Å**, or coverage **50–80%**, or mean pLDDT in the confident-but-not-strong range | Recognises that moderate disagreement can still come from local mobility, loop disorder, or partial chain mismatch. citeturn25search1turn10search3 |
| **Fail** | RMSD > **4.0 Å**, or coverage < **50%**, or mean pLDDT < **70** for AF2 / < **60** for ESMFold | Indicates either genuine refolding disagreement or very weak predictor confidence. citeturn25search1turn31view2 |
| **Inconclusive** | No usable B-factors, severe sequence mismatch, or too few matched Cα atoms | Better than giving a false sense of certainty. |

Those thresholds should be presented as **heuristics**, not universal truth. That wording matters because the field itself is now debating the limitations of pure refolding metrics for flexible structures. citeturn10search3turn14search11

For demo data, the safest recommendation is to use **synthetic controls**, because they show the value of the app without depending on the user’s access to RFdiffusion outputs:

- **Positive control:** the same PDB uploaded twice, or a trivially perturbed copy.  
- **Caution control:** a copy where one terminal helix is shifted by a few Å or one loop is deleted.  
- **Negative control:** an unrelated fold or a backbone with a rotated secondary-structure element.

If you want a more realistic public example later, BindCraft and other public design repos provide reference cases and example datasets, but for a one-evening MVP synthetic controls are better because they are deterministic and easy to understand. citeturn12view1turn13search0

A concise implementation plan:

```text
designcheck/
├─ app.py
├─ designcheck/
│  ├─ io.py            # PDB loading, chain extraction, sequence extraction, pLDDT parsing
│  ├─ match.py         # residue matching by index or sequence alignment
│  ├─ metrics.py       # superposition, RMSD, per-residue deviations, summaries
│  ├─ verdict.py       # pass/caution/fail/inconclusive logic
│  ├─ examples.py      # bundled demo pairs
│  └─ ui_helpers.py    # Streamlit formatting and downloads
├─ tests/
│  ├─ test_identity.py
│  ├─ test_renumbered.py
│  ├─ test_missing_residues.py
│  └─ test_low_coverage.py
├─ requirements.txt
└─ README.md
```

Recommended libraries: **Streamlit**, **Biotite**, **NumPy**, **pandas**, and optionally **Plotly** for charts. If you want a structural overlay, **py3Dmol** is a nice-to-have, not a must-have. Biotite is attractive because it already supports PDB structure loading with extra fields like `b_factor`, RMSD calculation, and superposition; Biopython is a perfectly good fallback if you prefer its parser and `Superimposer`. citeturn19search1turn19search9turn19search0turn28view0

```mermaid
timeline
    title One-evening MVP build
    section Parsing
      File upload and chain selection : 30m
      Sequence extraction and pLDDT parsing : 30m
    section Matching
      Index-based matching : 20m
      Sequence-alignment fallback : 40m
    section Metrics
      C-alpha superposition and RMSD : 25m
      Per-residue deviation table and CSV : 30m
    section UI
      Summary cards and verdict logic : 30m
      Example datasets and README : 25m
    section Tests
      Identity renumber missing-loop cases : 30m
```

## Go or no-go

This is a **go**.

It is worth building publicly because the evidence supports all three parts of the argument at once: the step is scientifically central, practitioners repeatedly encounter friction at exactly this stage, and the existing tooling is either buried in larger pipelines or too heavyweight for simple day-to-day QC. citeturn31view2turn12view0turn6view1turn33view2turn15view0

The only strategic warning is naming and positioning. If you call the MVP a full “designability checker”, some expert users will reasonably object that true designability in recent papers is a multi-sequence, often best-of-N, backbone-level concept. If instead you call it a **self-consistency checker for a design/refold pair**, you will be accurate, useful, and much harder to criticise. citeturn21view2turn3search4

The priority order should therefore be:

1. **Two-PDB upload, chain selection, residue matching, Cα RMSD**  
2. **Per-residue deviation plot and CSV export**  
3. **pLDDT parsing and predictor-aware verdict thresholds**  
4. **Polished examples and README screenshots**  
5. **Later:** TM-score, folder-wide dashboard, interface PAE scoring for binders. citeturn29search0turn30view0turn6view1

## Prioritised sources

The most important papers for grounding the workflow and pain point are RFdiffusion in *Nature* (2023), ProteinMPNN in *Science* (2022), ColabFold in *Nature Methods* (2022), ESMFold in *Science* (2023), the 2025 *Nature Machine Intelligence* paper on sparse denoising and designability thresholds, and the 2025 *Bioinformatics* paper on CoFlow’s use of scRMSD. citeturn0search0turn0search1turn9search8turn7search9turn31view2turn31view1

The best official documentation for confidence metrics and output parsing is the EMBL-EBI AlphaFold training material on pLDDT, PAE, pTM/ipTM, ColabFold outputs, and AlphaFold Server JSON outputs, plus the official ESM repository examples for ESMFold PDB output and pLDDT in the B-factor field. citeturn26search2turn26search0turn26search3turn9search2turn9search10turn28view0

The strongest public community evidence comes from RFdiffusion issue #32 on the missing local designability script, RFdiffusion issue #88 on interface PAE confusion, LigandMPNN issue #70 on high scRMSD after RFdiffusion2 → LigandMPNN → AF3, RFdiffusion issue #423 on RMSD and i_pAE instability in hotspot-guided binder design, and the Reddit ProteinDesign thread recommending AlphaFold refolding plus RMSD and pLDDT filtering. citeturn12view0turn6view1turn5view1turn5view2turn16search0

The most relevant existing-tool references are the ColabDesign repo, the ColabFold repo, BindCraft and its wiki, the aqlaboratory in-silico design pipeline, the ColabFold multimer analysis script on Zenodo, and the early-stage BinderDiffuser repository. citeturn33view1turn33view0turn33view2turn12view2turn15view0turn30view0turn12view1