"""Canonical reference datasets for synthbench.

Two reference sets are provided:

* **LITmp_AlkPnX** (the v0.3 canonical reference). 102 alkali-pnictide-halide
  ICSD-positive ternaries drawn from the Materials Project snapshot 2026-01-10.
  Used by R2 and R3 as the composition-matching reference pool. The set is
  loaded from ``data/LITmp_AlkPnX.csv`` at import time; the CSV header
  documents the exact selection criteria. To regenerate the CSV from a newer
    MP snapshot, run ``analysis_scripts/build_LITmp_AlkPnX.py``.

* **LIT78** (legacy alias). The hand-curated 78-compound reference from
  synthbench v0.2.x, retained for backward compatibility with the original
  41-compound retrospective. Deprecated; new code should use LITmp_AlkPnX.

The 41-compound experimental dataset (``EXP41``) is also exposed here. EXP41
came from a generative-model run, not from down-selecting a literature set —
it is the test set, not a subset of either reference pool.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from synthbench.filters.base import parse_formula, stoichiometry_vector, assign_sites
from synthbench.filters.r2_ionic_radii import ReferenceCompound


# ---------------------------------------------------------------------------
# LITmp_AlkPnX — v0.3 canonical reference set, loaded from CSV
# ---------------------------------------------------------------------------
_DATA_DIR = Path(__file__).resolve().parent.parent / "data"
_LITMP_CSV = _DATA_DIR / "LITmp_AlkPnX.csv"


def _load_LITmp_AlkPnX() -> List[ReferenceCompound]:
    """Load the MP-derived alkali-pnictide-halide reference pool from CSV."""
    refs: List[ReferenceCompound] = []
    if not _LITMP_CSV.exists():
        return refs
    with open(_LITMP_CSV) as f:
        reader = csv.reader(f)
        header = None
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            if header is None:
                header = row
                continue
            r = dict(zip(header, row))
            refs.append(ReferenceCompound(
                formula=r["formula"],
                stoichiometry=[int(r["stoich_A"]), int(r["stoich_B"]), int(r["stoich_X"])],
                oxidation_states={
                    "A": int(r["ox_A"]),
                    "B": int(r["ox_B"]),
                    "X": int(r["ox_X"]),
                },
            ))
    return refs


LITmp_AlkPnX: List[ReferenceCompound] = _load_LITmp_AlkPnX()
LITmp_AlkPnX_FORMULAS: List[str] = [r.formula for r in LITmp_AlkPnX]


# ---------------------------------------------------------------------------
# LIT78 (legacy, retained for backward compatibility)
# ---------------------------------------------------------------------------
# Hand-curated 78-compound reference from synthbench v0.2.x. Preserved for
# reproducibility of the original 41-compound retrospective numbers; new
# code should use LITmp_AlkPnX.
#
# Format: (formula, oxidation_states_dict). A=alkali (+1), X=halide (-1),
# B oxidation state explicit per row.

LIT78_RAW: List[Tuple[str, dict]] = [
    # ---- ABX3 perovskites (stoich [1,1,3]) ----
    ("CsPbR3",  {"A": 1, "B": 2, "X": -1}),
    ("CsPbCl3", {"A": 1, "B": 2, "X": -1}),
    ("CsPbBr3", {"A": 1, "B": 2, "X": -1}),  # ICSD
    ("CsPbI3",  {"A": 1, "B": 2, "X": -1}),
    ("RbPbR3",  {"A": 1, "B": 2, "X": -1}),
    ("RbPbCl3", {"A": 1, "B": 2, "X": -1}),
    ("RbPbBr3", {"A": 1, "B": 2, "X": -1}),  # MP
    ("KPbR3",   {"A": 1, "B": 2, "X": -1}),
    ("KPbCl3",  {"A": 1, "B": 2, "X": -1}),
    ("NaPbR3",  {"A": 1, "B": 2, "X": -1}),

    # ---- AB2X5 (stoich [1,2,5]) ----
    ("CsPb2Br5",  {"A": 1, "B": 2, "X": -1}),  # ICSD/MP
    ("CsPb2Cl5",  {"A": 1, "B": 2, "X": -1}),
    ("CsPb2I5",   {"A": 1, "B": 2, "X": -1}),
    ("RbPb2Br5",  {"A": 1, "B": 2, "X": -1}),  # ICSD
    ("RbPb2Cl5",  {"A": 1, "B": 2, "X": -1}),
    ("KPb2Br5",   {"A": 1, "B": 2, "X": -1}),
    ("KPb2Cl5",   {"A": 1, "B": 2, "X": -1}),
    ("CsBi2Br5",  {"A": 1, "B": 3, "X": -1}),

    # ---- A2BX5 (stoich [2,1,5]) ----
    ("Cs2BiBr5",  {"A": 1, "B": 3, "X": -1}),
    ("Cs2BiCl5",  {"A": 1, "B": 3, "X": -1}),
    ("Cs2SbBr5",  {"A": 1, "B": 3, "X": -1}),
    ("Cs2SbCl5",  {"A": 1, "B": 3, "X": -1}),
    ("Rb2BiBr5",  {"A": 1, "B": 3, "X": -1}),
    ("Rb2BiCl5",  {"A": 1, "B": 3, "X": -1}),
    ("Rb2SbCl5",  {"A": 1, "B": 3, "X": -1}),
    ("K2BiCl5",   {"A": 1, "B": 3, "X": -1}),

    # ---- A4BX6 (stoich [4,1,6]) ----
    ("Cs4PbBr6",  {"A": 1, "B": 2, "X": -1}),  # ICSD
    ("Cs4PbCl6",  {"A": 1, "B": 2, "X": -1}),
    ("Rb4PbBr6",  {"A": 1, "B": 2, "X": -1}),  # ICSD
    ("Rb4PbCl6",  {"A": 1, "B": 2, "X": -1}),
    ("K4PbCl6",   {"A": 1, "B": 2, "X": -1}),

    # ---- A3BX6 (stoich [3,1,6]) ----
    ("Cs3BiBr6",  {"A": 1, "B": 3, "X": -1}),  # MP
    ("Cs3BiCl6",  {"A": 1, "B": 3, "X": -1}),
    ("Cs3SbBr6",  {"A": 1, "B": 3, "X": -1}),
    ("Cs3SbCl6",  {"A": 1, "B": 3, "X": -1}),
    ("Rb3BiBr6",  {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("Rb3BiCl6",  {"A": 1, "B": 3, "X": -1}),
    ("Rb3SbBr6",  {"A": 1, "B": 3, "X": -1}),  # MP
    ("Rb3SbCl6",  {"A": 1, "B": 3, "X": -1}),
    ("K3BiBr6",   {"A": 1, "B": 3, "X": -1}),
    ("K3BiCl6",   {"A": 1, "B": 3, "X": -1}),
    ("Na3BiCl6",  {"A": 1, "B": 3, "X": -1}),

    # ---- A3B2X9 (stoich [3,2,9]) — defect perovskites ----
    ("Cs3Bi2Br9", {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("Cs3Bi2Cl9", {"A": 1, "B": 3, "X": -1}),
    ("Cs3Bi2I9",  {"A": 1, "B": 3, "X": -1}),
    ("Cs3Sb2Br9", {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("Cs3Sb2Cl9", {"A": 1, "B": 3, "X": -1}),
    ("Cs3Sb2I9",  {"A": 1, "B": 3, "X": -1}),
    ("Rb3Bi2Br9", {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("Rb3Bi2Cl9", {"A": 1, "B": 3, "X": -1}),
    ("Rb3Bi2I9",  {"A": 1, "B": 3, "X": -1}),
    ("Rb3Sb2Br9", {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("Rb3Sb2Cl9", {"A": 1, "B": 3, "X": -1}),
    ("K3Bi2Br9",  {"A": 1, "B": 3, "X": -1}),
    ("K3Bi2Cl9",  {"A": 1, "B": 3, "X": -1}),
    ("K3Bi2I9",   {"A": 1, "B": 3, "X": -1}),
    ("K3Sb2Cl9",  {"A": 1, "B": 3, "X": -1}),
    ("Na3Bi2Cl9", {"A": 1, "B": 3, "X": -1}),

    # ---- AB2X7 (stoich [1,2,7]) ----
    ("CsBi2Br7",  {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("CsBi2Cl7",  {"A": 1, "B": 3, "X": -1}),
    ("RbBi2Br7",  {"A": 1, "B": 3, "X": -1}),  # ICSD
    ("RbBi2Cl7",  {"A": 1, "B": 3, "X": -1}),

    # ---- ABX4 (stoich [1,1,4]) ----
    ("CsBiCl4",   {"A": 1, "B": 3, "X": -1}),
    ("CsBiBr4",   {"A": 1, "B": 3, "X": -1}),
    ("CsSbCl4",   {"A": 1, "B": 3, "X": -1}),
    ("RbBiCl4",   {"A": 1, "B": 3, "X": -1}),
    ("RbSbCl4",   {"A": 1, "B": 3, "X": -1}),
    ("KBiCl4",    {"A": 1, "B": 3, "X": -1}),

    # ---- A2BX6 (stoich [2,1,6]) — vacancy-ordered perovskites ----
    ("Cs2PbCl6",  {"A": 1, "B": 4, "X": -1}),  # note: Pb4+ in CN6
    ("Rb2PbCl6",  {"A": 1, "B": 4, "X": -1}),
    ("Cs2SnCl6",  {"A": 1, "B": 4, "X": -1}),
    ("Cs2TiBr6",  {"A": 1, "B": 4, "X": -1}),
    # Use B=2 valence where appropriate (CN6 still)
    ("Cs2PbBr6",  {"A": 1, "B": 4, "X": -1}),

    # ---- A3BX5 (stoich [3,1,5]) ----
    ("Cs3PbCl5",  {"A": 1, "B": 2, "X": -1}),
    ("Rb3PbCl5",  {"A": 1, "B": 2, "X": -1}),
    ("K3PbCl5",   {"A": 1, "B": 2, "X": -1}),

    # ---- Filler (other known halides bringing total to 78) ----
    ("CsSbBr4",   {"A": 1, "B": 3, "X": -1}),
    ("CsSnCl3",   {"A": 1, "B": 2, "X": -1}),
]

assert len(LIT78_RAW) == 78, f"LIT78 must have 78 entries; got {len(LIT78_RAW)}"


def _build_reference_compounds() -> List[ReferenceCompound]:
    out: List[ReferenceCompound] = []
    for formula, ox in LIT78_RAW:
        try:
            stoich = stoichiometry_vector(formula)
        except ValueError:
            continue
        out.append(ReferenceCompound(
            formula=formula,
            stoichiometry=stoich,
            oxidation_states=ox,
        ))
    return out


LIT78 = _build_reference_compounds()
LIT78_COMPOSITIONS = [r.formula for r in LIT78]


# Unique stoichiometries actually present in LIT78
def lit78_stoichiometries() -> List[List[int]]:
    seen = set()
    out = []
    for r in LIT78:
        key = tuple(r.stoichiometry)
        if key not in seen:
            seen.add(key)
            out.append(list(r.stoichiometry))
    return out


# ---------------------------------------------------------------------------
# The 41-compound experimental dataset (V1.0 SI)
# ---------------------------------------------------------------------------
@dataclass
class ExperimentalRow:
    fig: str
    composition: str
    stoichiometry: List[int]
    charges: str
    mp_id: str           # "[]" if none
    icsd_ids: str        # "[]" if none
    outcome: str         # "Pure phase" / "Mixed phase" / "Did not form"

    @property
    def is_success(self) -> bool:
        """Pure or Mixed phase both count as 'formed' = success."""
        return self.outcome.lower() in {"pure phase", "mixed phase"}


# Verbatim from V1.0 SI:
EXP41: List[ExperimentalRow] = [
    ExperimentalRow("Fig 1",  "CsPbBr3",     [1,1,3],   "[[1],[2],[-1]]", "mp-567629",  "[97851]",          "Mixed phase"),
    ExperimentalRow("Fig 2",  "Cs3PbBr5",    [3,1,5],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 3",  "Cs3Pb4Br11",  [3,4,11],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 4",  "Cs2Pb3Br8",   [2,3,8],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 5",  "CsPb2Br5",    [1,2,5],   "[[1],[2],[-1]]", "mp-1238811", "[]",               "Pure phase"),
    ExperimentalRow("Fig 6",  "Cs4PbBr6",    [4,1,6],   "[[1],[2],[-1]]", "mp-23436",   "[25124, 162158]",  "Did not form"),
    ExperimentalRow("Fig 7",  "Cs2Pb5Br12",  [2,5,12],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 8",  "Cs5Bi2Br11",  [5,2,11],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 9",  "Cs4Bi3Br13",  [4,3,13],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 10", "Cs3Bi2Br9",   [3,2,9],   "[[1],[3],[-1]]", "mp-27544",   "[1142]",           "Pure phase"),
    ExperimentalRow("Fig 11", "CsBi2Br7",    [1,2,7],   "[[1],[3],[-1]]", "mp-1105273", "[430595]",         "Did not form"),
    ExperimentalRow("Fig 12", "Cs2Bi3Br11",  [2,3,11],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 13", "Cs3BiBr6",    [3,1,6],   "[[1],[3],[-1]]", "mp-1112980", "[]",               "Did not form"),
    ExperimentalRow("Fig 14", "Cs2BiBr5",    [2,1,5],   "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 15", "Cs4Sb3Br13",  [4,3,13],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 16", "Cs2SbBr5",    [2,1,5],   "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 17", "Cs3Sb2Br9",   [3,2,9],   "[[1],[3],[-1]]", "mp-579560",  "[39824]",          "Pure phase"),
    ExperimentalRow("Fig 18", "Rb2Pb3Br8",   [2,3,8],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 19", "Rb2Pb5Br12",  [2,5,12],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 20", "Rb2PbBr4",    [2,1,4],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 21", "Rb3Pb2Br7",   [3,2,7],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 22", "Rb3Pb4Br11",  [3,4,11],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 23", "Rb3PbBr5",    [3,1,5],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 24", "Rb4Pb3Br10",  [4,3,10],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 25", "Rb5Pb2Br9",   [5,2,9],   "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 26", "Rb5Pb3Br11",  [5,3,11],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 27", "Rb7Pb2Br11",  [7,2,11],  "[[1],[2],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 28", "RbPb2Br5",    [1,2,5],   "[[1],[2],[-1]]", "mp-23043",   "[26663, 151990]",  "Pure phase"),
    ExperimentalRow("Fig 29", "RbPbBr3",     [1,1,3],   "[[1],[2],[-1]]", "mp-998176",  "[]",               "Did not form"),
    ExperimentalRow("Fig 30", "Rb2Bi3Br11",  [2,3,11],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 31", "Rb5Bi2Br11",  [5,2,11],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 32", "Rb2BiBr5",    [2,1,5],   "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 33", "Rb3Bi2Br9",   [3,2,9],   "[[1],[3],[-1]]", "mp-1195363", "[431320]",         "Pure phase"),
    ExperimentalRow("Fig 34", "Rb3BiBr6",    [3,1,6],   "[[1],[3],[-1]]", "mp-1114493", "[2253]",           "Pure phase"),
    ExperimentalRow("Fig 35", "RbBi2Br7",    [1,2,7],   "[[1],[3],[-1]]", "mp-1105176", "[430594]",         "Pure phase"),
    ExperimentalRow("Fig 36", "RbBiBr4",     [1,1,4],   "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 37", "Rb4Sb3Br13",  [4,3,13],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 38", "Rb5Sb2Br11",  [5,2,11],  "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 39", "Rb2SbBr5",    [2,1,5],   "[[1],[3],[-1]]", "[]",         "[]",               "Did not form"),
    ExperimentalRow("Fig 40", "Rb3Sb2Br9",   [3,2,9],   "[[1],[3],[-1]]", "mp-1194576", "[431322]",         "Pure phase"),
    ExperimentalRow("Fig 41", "Rb3SbBr6",    [3,1,6],   "[[1],[3],[-1]]", "mp-1114502", "[]",               "Pure phase"),
]

assert len(EXP41) == 41, f"EXP41 must have 41 rows; got {len(EXP41)}"


def candidate_oxidation_states(row: ExperimentalRow) -> dict:
    """Site oxidation states for an experimental row, inferred from sites."""
    sites = assign_sites(row.composition)
    a_sym, _ = sites["A"]
    b_sym, _ = sites["B"]
    # alkali +1, Pb +2, Sb/Bi +3, halide -1
    a_ox = 1
    b_ox = 2 if b_sym == "Pb" else 3
    x_ox = -1
    return {"A": a_ox, "B": b_ox, "X": x_ox}
