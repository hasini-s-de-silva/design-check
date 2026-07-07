"""PDB parsing: chain extraction, Cα coordinates, sequences, and pLDDT (B-factor).

Pure-Python parser for the columns DesignCheck needs. We only read ATOM/HETATM
records and keep, per residue, the Cα atom coordinate, residue name/number,
insertion code, and B-factor. No external structural libraries are required.
"""

from __future__ import annotations

import io
import re
import zipfile
from dataclasses import dataclass, field

import numpy as np

# Three-letter -> one-letter amino acid codes. 'X' for anything unrecognised.
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}


@dataclass
class Residue:
    """A single residue's Cα-level information."""

    resseq: int          # author residue sequence number
    icode: str           # insertion code (usually blank)
    resname: str         # three-letter residue name
    ca: np.ndarray       # (3,) Cα coordinate
    bfactor: float       # Cα B-factor (pLDDT for predictor outputs)

    @property
    def one_letter(self) -> str:
        return THREE_TO_ONE.get(self.resname.upper(), "X")

    @property
    def res_id(self) -> tuple[int, str]:
        return (self.resseq, self.icode)


@dataclass
class Chain:
    """An ordered list of residues sharing a chain id."""

    chain_id: str
    residues: list[Residue] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.residues)

    @property
    def sequence(self) -> str:
        return "".join(r.one_letter for r in self.residues)

    @property
    def ca_coords(self) -> np.ndarray:
        if not self.residues:
            return np.empty((0, 3))
        return np.vstack([r.ca for r in self.residues])

    @property
    def bfactors(self) -> np.ndarray:
        return np.array([r.bfactor for r in self.residues], dtype=float)


@dataclass
class Structure:
    """A parsed structure: chains in file order, keyed by chain id."""

    chains: dict[str, Chain] = field(default_factory=dict)
    source_name: str = ""

    @property
    def chain_ids(self) -> list[str]:
        return list(self.chains.keys())

    def longest_chain(self) -> Chain | None:
        if not self.chains:
            return None
        return max(self.chains.values(), key=len)

    def get(self, chain_id: str) -> Chain | None:
        return self.chains.get(chain_id)


def _parse_atom_line(line: str):
    """Parse one ATOM/HETATM line into fixed PDB columns.

    Returns a dict or None if the line is not a usable Cα atom record.
    Uses fixed-width PDB columns (spec-compliant), which is robust to the
    space-vs-tab and missing-field issues that split-on-whitespace hits.
    """
    atom_name = line[12:16].strip()
    if atom_name != "CA":
        return None

    # Skip alternate locations other than the first ('' or 'A').
    altloc = line[16:17].strip()
    if altloc not in ("", "A"):
        return None

    resname = line[17:20].strip()
    chain_id = line[21:22].strip() or " "
    try:
        resseq = int(line[22:26])
    except ValueError:
        return None
    icode = line[26:27].strip()

    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except ValueError:
        return None

    bfactor_field = line[60:66].strip()
    try:
        bfactor = float(bfactor_field)
    except ValueError:
        bfactor = float("nan")

    return {
        "resname": resname,
        "chain_id": chain_id,
        "resseq": resseq,
        "icode": icode,
        "ca": np.array([x, y, z], dtype=float),
        "bfactor": bfactor,
    }


def parse_pdb(text: str, source_name: str = "") -> Structure:
    """Parse PDB text into a Structure of Cα residues.

    Only the first model is read (parsing stops at ENDMDL). Standard amino
    acids and common modified residues (MSE, etc.) are kept; obvious ligands
    /waters without a Cα are naturally skipped since we only keep Cα atoms.
    """
    structure = Structure(source_name=source_name)
    seen_keys: set[tuple[str, int, str]] = set()

    for line in text.splitlines():
        rec = line[:6]
        if rec == "ENDMDL":
            break
        if rec not in ("ATOM  ", "HETATM"):
            continue

        parsed = _parse_atom_line(line)
        if parsed is None:
            continue

        # Only accept residues that look like amino acids (have a known code
        # or are a HETATM standing in for one, e.g. MSE). We keep 'X' too but
        # dedupe on chain+resseq+icode to avoid double-counting altlocs.
        key = (parsed["chain_id"], parsed["resseq"], parsed["icode"])
        if key in seen_keys:
            continue
        seen_keys.add(key)

        chain = structure.chains.get(parsed["chain_id"])
        if chain is None:
            chain = Chain(chain_id=parsed["chain_id"])
            structure.chains[parsed["chain_id"]] = chain

        chain.residues.append(
            Residue(
                resseq=parsed["resseq"],
                icode=parsed["icode"],
                resname=parsed["resname"],
                ca=parsed["ca"],
                bfactor=parsed["bfactor"],
            )
        )

    return structure


# --- upload / ColabFold ZIP handling --------------------------------------

_RANK_RE = re.compile(r"rank[_-]?0*(\d+)", re.IGNORECASE)


def _rank_key(name: str) -> tuple[int, str]:
    """Sort key that respects ColabFold `rank_001` ordering when present."""
    m = _RANK_RE.search(name)
    return (int(m.group(1)) if m else 10_000, name.lower())


def read_uploaded_structures(filename: str, data: bytes) -> list[tuple[str, str]]:
    """Return [(name, pdb_text), ...] from an uploaded PDB or a ColabFold ZIP.

    - A ``.pdb``/``.ent`` file → a single entry.
    - A ``.zip`` (e.g. a ColabFold result bundle) → every ``.pdb`` entry inside,
      ordered by ColabFold rank when the filenames contain ``rank_00N``. Other
      contents (JSON scores, PNGs, configs) are ignored — we do not parse PAE.

    Malformed ZIP entries are skipped rather than raising, so one bad member
    cannot sink the batch.
    """
    lower = filename.lower()
    if lower.endswith(".zip"):
        out: list[tuple[str, str]] = []
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as zf:
                members = [
                    n for n in zf.namelist()
                    if n.lower().endswith((".pdb", ".ent"))
                    and not n.split("/")[-1].startswith((".", "__"))
                ]
                for n in sorted(members, key=_rank_key):
                    try:
                        text = zf.read(n).decode("utf-8", errors="replace")
                    except Exception:
                        continue
                    out.append((n.split("/")[-1], text))
        except zipfile.BadZipFile:
            return []
        return out
    return [(filename, data.decode("utf-8", errors="replace"))]


# --- pLDDT handling -------------------------------------------------------

@dataclass
class PLDDTSummary:
    available: bool
    mean: float
    median: float
    n: int
    rescaled: bool          # True if 0-1 B-factors were rescaled to 0-100
    note: str = ""
    meaningful: bool = True  # False if B-factors look like real experimental Bs

    @property
    def usable(self) -> bool:
        """Available AND meaningful as pLDDT (not an experimental structure)."""
        return self.available and self.meaningful


def summarise_plddt(bfactors: np.ndarray) -> PLDDTSummary:
    """Summarise pLDDT from a set of Cα B-factors, defensively.

    - Drops NaNs.
    - If every non-zero value lies in (0, 1.5], rescales to 0-100 and flags it
      (some ESMFold/Atlas exports store pLDDT on a 0-1 scale).
    - If all B-factors are zero/blank, reports unavailable (common for
      poly-glycine RFdiffusion backbones, which carry no confidence signal).
    - If any B-factor exceeds 100, the values cannot be pLDDT (pLDDT ∈ [0,100]),
      so the file is almost certainly an *experimental* structure. We still
      report the stats but flag them as not-meaningful so the verdict falls back
      to geometry only rather than trusting a bogus "pLDDT".
    """
    vals = bfactors[~np.isnan(bfactors)]
    if vals.size == 0:
        return PLDDTSummary(False, float("nan"), float("nan"), 0, False,
                            "No numeric B-factors found.")

    nonzero = vals[vals != 0]
    if nonzero.size == 0:
        return PLDDTSummary(False, float("nan"), float("nan"), 0, False,
                            "All B-factors are zero — no confidence signal "
                            "(e.g. a bare designed backbone).")

    # Experimental structures have B-factors well above the pLDDT 0-100 range.
    if float(np.max(nonzero)) > 100.0:
        return PLDDTSummary(
            available=True,
            mean=float(np.mean(nonzero)),
            median=float(np.median(nonzero)),
            n=int(nonzero.size),
            rescaled=False,
            note="B-factors exceed 100, so they are real crystallographic "
                 "B-factors, not pLDDT — this looks like an experimental "
                 "structure. Confidence is ignored; the verdict uses geometry "
                 "only.",
            meaningful=False,
        )

    rescaled = False
    if np.all((nonzero > 0) & (nonzero <= 1.5)):
        nonzero = nonzero * 100.0
        rescaled = True

    note = ""
    if rescaled:
        note = "B-factors looked like a 0–1 scale and were rescaled ×100 (heuristic)."

    return PLDDTSummary(
        available=True,
        mean=float(np.mean(nonzero)),
        median=float(np.median(nonzero)),
        n=int(nonzero.size),
        rescaled=rescaled,
        note=note,
        meaningful=True,
    )


# --- ColabFold model de-duplication ---------------------------------------

def _model_key(name: str) -> str:
    """Normalise a ColabFold PDB name so relaxed/unrelaxed copies collide.

    `x_relaxed_rank_001_model_3.pdb` and `x_unrelaxed_rank_001_model_3.pdb`
    map to the same key, so the pair is recognised as one prediction.
    """
    base = name.split("/")[-1].lower()
    base = base.replace("unrelaxed", "").replace("relaxed", "")
    return re.sub(r"_+", "_", base)


def dedupe_colabfold_models(
    entries: list[tuple[str, str]],
) -> tuple[list[tuple[str, str]], list[str]]:
    """Drop ColabFold relaxed/unrelaxed duplicates of the same model.

    ColabFold ships both an Amber-*relaxed* and a raw *unrelaxed* PDB per ranked
    model; ingesting all `.pdb` entries would double-count every prediction. We
    keep the **unrelaxed** (raw) prediction — the form self-consistency papers
    score — and note how many relaxed copies were dropped. Entries that are not
    ColabFold-style are passed through untouched and order is preserved.

    Returns (deduped_entries, notes).
    """
    chosen: dict[str, tuple[str, str]] = {}
    order: list[str] = []
    dropped = 0
    for name, text in entries:
        low = name.lower()
        is_cf = ("relaxed" in low) and ("rank" in low)
        if not is_cf:
            # Non-ColabFold entry: key on the raw name so it is never merged.
            key = "raw::" + name
            if key not in chosen:
                chosen[key] = (name, text)
                order.append(key)
            continue
        key = _model_key(name)
        prefer_unrelaxed = "unrelaxed" in low
        if key not in chosen:
            chosen[key] = (name, text)
            order.append(key)
        else:
            dropped += 1
            # Replace a previously-kept relaxed copy with the unrelaxed one.
            if prefer_unrelaxed and "unrelaxed" not in chosen[key][0].lower():
                chosen[key] = (name, text)

    notes: list[str] = []
    if dropped:
        notes.append(
            f"ColabFold: dropped {dropped} relaxed duplicate(s); kept the raw "
            "unrelaxed prediction for each model."
        )
    return [chosen[k] for k in order], notes
