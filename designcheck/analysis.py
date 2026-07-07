"""Per-pair analysis and multi-refold aggregation.

This is the reusable core shared by single-pair mode and the V2 best-of-N
workflow (one designed backbone vs. many refolds). ``analyze_pair`` runs the
full metric stack for one design/refold pair; the aggregation helpers rank
refolds, make an honest best-of-N designability call, find consensus deviation
hotspots, and produce a plain-language diagnosis.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .match import MatchResult, match_residues, motif_mask
from .metrics import (
    CoreRMSDResult,
    SuperpositionResult,
    core_rmsd,
    motif_rmsd,
    superpose,
    terminus_trimmed_rmsd,
    tm_score,
)
from .pdb_io import Chain, PLDDTSummary, summarise_plddt
from .verdict import Verdict, decide

# Rank order for sorting (lower is better).
VERDICT_RANK = {"PASS": 0, "CAUTION": 1, "FAIL": 2, "INCONCLUSIVE": 3}

# Literature designability thresholds (best-of-N rate metric) and baselines.
DESIGNABLE_RMSD = 2.0
DESIGNABLE_PLDDT = 70.0
NATURAL_SCRMSD = 0.90        # natural proteins refold at ~0.9 Å (sanity baseline)
TERMINUS_WINDOW = 3          # residues at each chain end treated as "terminal"


@dataclass
class PairResult:
    """Everything computed for one design/refold pair (or a failure record)."""

    name: str
    ok: bool
    error: str | None = None
    match: MatchResult | None = None
    sup: SuperpositionResult | None = None
    plddt: PLDDTSummary | None = None
    tm: float = float("nan")
    core: CoreRMSDResult | None = None
    term_rmsd: float = float("nan")   # RMSD with termini trimmed
    motif_val: float = float("nan")
    motif_n: int = 0
    motif_selected: bool = False
    mmask: np.ndarray | None = None
    verdict: Verdict | None = None

    @property
    def is_designable(self) -> bool:
        """Literature best-of-N criterion: scRMSD < 2 Å AND pLDDT > 70.

        pLDDT is only required when it is usable (present and meaningful); a bare
        backbone or experimental structure is judged on geometry alone.
        """
        if not self.ok:
            return False
        if self.rmsd >= DESIGNABLE_RMSD:
            return False
        if self.plddt and self.plddt.usable and self.plddt.mean <= DESIGNABLE_PLDDT:
            return False
        return True

    # Convenience accessors used by ranking / tables.
    @property
    def rmsd(self) -> float:
        return self.sup.rmsd if self.sup else float("nan")

    @property
    def coverage(self) -> float:
        return self.match.coverage if self.match else 0.0

    @property
    def n_matched(self) -> int:
        return self.match.n_matched if self.match else 0

    @property
    def label(self) -> str:
        return self.verdict.label if self.verdict else "INCONCLUSIVE"

    @property
    def core_rmsd(self) -> float:
        return self.core.core_rmsd if self.core else float("nan")

    @property
    def mean_plddt(self) -> float:
        return self.plddt.mean if (self.plddt and self.plddt.usable) else float("nan")


def analyze_pair(
    design_chain: Chain,
    refold_chain: Chain,
    name: str,
    predictor: str = "AF2/ColabFold",
    motif_resseqs: set[int] | None = None,
    min_match: int = 3,
    rmsd_pass: float | None = None,
    plddt_cutoff: float | None = None,
) -> PairResult:
    """Run the full metric stack for one pair, capturing failures per file.

    Never raises: a malformed or incomparable refold becomes an ``ok=False``
    record so one bad file cannot abort a whole batch.
    """
    try:
        match = match_residues(design_chain, refold_chain)
        if match.n_matched < min_match:
            return PairResult(
                name, False,
                error=f"only {match.n_matched} residues matched the design "
                      f"(method: {match.method})",
            )
        sup = superpose(match.design_ca, match.refold_ca)
        plddt = summarise_plddt(refold_chain.bfactors)
        tm = tm_score(sup.per_residue_dev, match.n_design)
        core = core_rmsd(match.design_ca, match.refold_ca, sup.per_residue_dev)
        term_val, _ = terminus_trimmed_rmsd(match.design_ca, match.refold_ca,
                                            k=TERMINUS_WINDOW)

        motif_val, motif_n = float("nan"), 0
        mmask = None
        motif_selected = bool(motif_resseqs)
        if motif_resseqs:
            mmask = motif_mask(match, motif_resseqs)
            motif_val, motif_n = motif_rmsd(match.design_ca, match.refold_ca, mmask)

        verdict = decide(
            rmsd=sup.rmsd,
            coverage=match.coverage,
            n_matched=match.n_matched,
            plddt_available=plddt.usable,   # experimental Bs → geometry-only
            plddt_mean=plddt.mean,
            predictor=predictor,
            seq_identity=match.seq_identity,
            tm_score=tm,
            rmsd_pass=rmsd_pass,
            plddt_cutoff=plddt_cutoff,
        )
        return PairResult(
            name, True, None, match, sup, plddt, tm, core, term_val,
            motif_val, motif_n, motif_selected, mmask, verdict,
        )
    except Exception as exc:  # defensive: keep the batch alive
        return PairResult(name, False, error=str(exc))


def rank_pairs(results: list[PairResult]) -> list[PairResult]:
    """Successful pairs, best first: verdict rank, then RMSD, then higher TM."""
    ok = [r for r in results if r.ok]
    ok.sort(key=lambda r: (VERDICT_RANK[r.label], r.rmsd, -_nan0(r.tm)))
    return ok


def _nan0(x: float) -> float:
    return 0.0 if (x is None or np.isnan(x)) else x


@dataclass
class Designability:
    label: str          # PASS / CAUTION / FAIL / INCONCLUSIVE (best-of-N call)
    n_total: int
    n_ok: int
    n_pass: int
    n_caution: int
    n_fail: int
    n_designable: int   # refolds meeting scRMSD<2 & pLDDT>70 (literature rate)
    best: PairResult | None

    @property
    def designable_rate(self) -> float:
        return (self.n_designable / self.n_ok) if self.n_ok else 0.0


def designability(results: list[PairResult]) -> Designability:
    """Best-of-N call: the backbone is judged by its *best* refold.

    Mirrors how designability is defined in the literature (design N sequences,
    keep the best refold). The label is the best refold's verdict; the
    designable *rate* is the fraction meeting scRMSD < 2 Å and pLDDT > 70.
    """
    ranked = rank_pairs(results)
    labels = [r.label for r in ranked]
    best = ranked[0] if ranked else None
    return Designability(
        label=(best.label if best else "INCONCLUSIVE"),
        n_total=len(results),
        n_ok=len(ranked),
        n_pass=labels.count("PASS"),
        n_caution=labels.count("CAUTION"),
        n_fail=labels.count("FAIL"),
        n_designable=sum(1 for r in ranked if r.is_designable),
        best=best,
    )


def terminal_resseqs(design_chain: Chain, k: int = TERMINUS_WINDOW) -> set[int]:
    """Residue numbers of the first and last ``k`` residues of the design."""
    res = design_chain.residues
    if len(res) <= 2 * k:
        return {r.resseq for r in res}
    return {r.resseq for r in res[:k]} | {r.resseq for r in res[-k:]}


def deviation_hotspots(
    results: list[PairResult],
    threshold: float = 2.0,
) -> "list[dict]":
    """Per-design-residue deviation aggregated across all successful refolds.

    A residue that deviates in *many* refolds is a consensus problem area
    (harder to encode / intrinsically mobile), which single-pair RMSD cannot
    reveal. Ranking is by **consensus** — the fraction of refolds where the
    residue exceeds ``threshold`` Å, then the **median** deviation — so a single
    wrong-fold refold (large deviation everywhere) cannot masquerade as a
    hotspot the way a mean-based ranking would. Each row also carries mean/max
    for context.
    """
    devs: dict[int, list[float]] = defaultdict(list)
    restype: dict[int, str] = {}
    for r in results:
        if not r.ok:
            continue
        for (d, _ref), dev in zip(r.match.pairs, r.sup.per_residue_dev):
            devs[d.resseq].append(float(dev))
            restype[d.resseq] = d.one_letter

    rows = []
    for resseq in sorted(devs):
        arr = np.array(devs[resseq])
        rows.append({
            "design_resseq": resseq,
            "residue": restype[resseq],
            "n_refolds": int(arr.size),
            "median_dev_A": round(float(np.median(arr)), 3),
            "mean_dev_A": round(float(arr.mean()), 3),
            "max_dev_A": round(float(arr.max()), 3),
            "frac_refolds_over_thresh": round(float(np.mean(arr > threshold)), 3),
        })
    # Consensus first: many refolds disagree, and they disagree typically
    # (median), not just because one refold blew up.
    rows.sort(key=lambda x: (x["frac_refolds_over_thresh"], x["median_dev_A"]),
              reverse=True)
    return rows


def _contiguous_ranges(nums: list[int]) -> list[tuple[int, int]]:
    """Collapse a sorted list of residue numbers into (start, end) ranges."""
    if not nums:
        return []
    nums = sorted(nums)
    ranges = [(nums[0], nums[0])]
    for n in nums[1:]:
        lo, hi = ranges[-1]
        if n == hi + 1:
            ranges[-1] = (lo, hi + 1)
        else:
            ranges.append((n, n))
    return ranges


def format_ranges(nums: list[int]) -> str:
    parts = []
    for lo, hi in _contiguous_ranges(nums):
        parts.append(f"{lo}" if lo == hi else f"{lo}–{hi}")
    return ", ".join(parts)


def consensus_hotspots(hotspots: list[dict], threshold: float = 2.0) -> list[dict]:
    """The subset of hotspot rows that are genuine consensus problem areas."""
    return [h for h in hotspots
            if h["median_dev_A"] > threshold
            and h["frac_refolds_over_thresh"] >= 0.5]


def diagnose(
    results: list[PairResult],
    hotspots: list[dict],
    hotspot_threshold: float = 2.0,
    design_length: int | None = None,
    terminus_resseqs: set[int] | None = None,
) -> list[str]:
    """Plain-language interpretation of a multi-refold run.

    Explains *why*, not just *whether*: it reports the best-of-N call, the
    designable rate, sequence sensitivity, and — crucially — whether consensus
    deviation is at the flexible **termini** (often benign) or **internal**
    loops/core (a stronger signal), which single-pair scRMSD cannot tell you.
    """
    d = designability(results)
    lines: list[str] = []
    n_failed_files = d.n_total - d.n_ok

    # 1. Overall best-of-N call.
    if d.n_ok == 0:
        lines.append(
            "No refold could be compared to the design — check that the files "
            "are the right structures and share a chain with the backbone."
        )
        return lines

    if d.n_pass > 0:
        lines.append(
            f"**Designable (best-of-N).** {d.n_pass} of {d.n_ok} refold(s) pass, "
            f"best being `{d.best.name}` at {d.best.rmsd:.2f} Å Cα RMSD / "
            f"TM-like {d.best.tm:.2f}. At least one sequence reproduces the backbone."
        )
    elif d.n_caution > 0 and d.label == "CAUTION":
        lines.append(
            f"**Borderline.** No clean pass, but the best refold `{d.best.name}` "
            f"is in the caution zone ({d.best.rmsd:.2f} Å, TM-like {d.best.tm:.2f}). "
            "Consider more sequences or a closer look at the hotspots below."
        )
    else:
        lines.append(
            f"**Not self-consistent.** All {d.n_ok} refold(s) fail; the best is "
            f"`{d.best.name}` at {d.best.rmsd:.2f} Å / TM-like {d.best.tm:.2f}. The "
            "backbone may be hard to encode, or none of these sequences fold to "
            "it — this is a backbone/sequence problem, not a tooling artefact."
        )

    # 2. Designable rate (the literature-standard batch summary).
    lines.append(
        f"**Designable rate:** {d.n_designable}/{d.n_ok} "
        f"({d.designable_rate:.0%}) meet scRMSD < {DESIGNABLE_RMSD:.0f} Å"
        f" and pLDDT > {DESIGNABLE_PLDDT:.0f}. "
        f"(For reference, natural proteins refold at ~{NATURAL_SCRMSD:.1f} Å.)"
    )

    # 3. Spread across sequences (only meaningful with several refolds).
    if d.n_ok >= 3 and d.n_pass > 0 and d.n_fail > 0:
        lines.append(
            f"**High sequence sensitivity:** {d.n_pass} pass but {d.n_fail} fail, "
            "so success depends on the specific sequence — keep sampling and "
            "filtering rather than trusting any single refold."
        )

    # 4. Consensus hotspots, terminus-aware.
    hot = consensus_hotspots(hotspots, hotspot_threshold)
    if hot:
        resnums = [h["design_resseq"] for h in hot]
        span = format_ranges(resnums)
        n_contig = len(_contiguous_ranges(resnums))
        where = "localised" if n_contig <= 2 else "spread out"

        term = terminus_resseqs or set()
        n_terminal = sum(1 for rn in resnums if rn in term)
        mostly_terminal = term and n_terminal >= max(1, int(0.6 * len(resnums)))

        msg = (f"**Deviation hotspots ({where}):** residues {span} disagree in "
               f"≥ half the refolds (median > {hotspot_threshold:.0f} Å). ")
        if mostly_terminal:
            msg += ("These sit at the chain **termini**, which are intrinsically "
                    "flexible and routinely inflate scRMSD — check the "
                    "terminus-trimmed RMSD; the core may be fine.")
        elif where == "localised":
            msg += ("This is an **internal** region (a loop or core segment), so "
                    "it is more likely real disagreement than terminal wobble — "
                    "inspect it before trusting the design.")
        else:
            msg += ("Broadly distributed disagreement is a strong signal of a "
                    "genuinely hard-to-realise backbone.")
        lines.append(msg)

        frac = len(hot) / (design_length or max(len(hotspots), 1))
        if frac and frac < 0.25 and d.n_pass == 0 and not mostly_terminal:
            lines.append(
                "Because the disagreement is concentrated, the global RMSD may "
                "be overstating the problem — check the core / terminus-trimmed "
                "RMSD columns."
            )
    else:
        lines.append(
            "No consensus hotspot: deviations are not concentrated at particular "
            "residues across refolds."
        )

    # 5. File issues.
    if n_failed_files:
        lines.append(
            f"{n_failed_files} uploaded file(s) could not be analysed and were "
            "skipped (see the ranking table)."
        )

    return lines
