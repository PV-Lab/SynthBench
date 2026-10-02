"""Common building blocks shared by the six filters."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


# R2/R3 site-matching rule, mutable by the harness:
#   "any"  -> site passes if candidate is within HR% of ANY reference (current code)
#   "mean" -> site passes if candidate is within HR% of the MEAN of references
#             (the method the R2/R3 docstrings describe; tests the original behavior)
MATCH_MODE = "any"
LOOSE_MATCH = False  # when True, R2/R3 drop the X-anion + B-charge reference restriction (looser throughput regime)
SIZE_CONSISTENT = False  # when True, R2 additionally requires r_A >= r_B (rejects size-inverted A/B assignments)


@dataclass
class FilterResult:
    """One filter's verdict on one composition."""

    filter_id: str
    composition: str
    passed: bool
    value: Optional[float] = None
    reason: str = ""
    extras: Dict[str, Any] = field(default_factory=dict)

    def __bool__(self) -> bool:  # convenience: ``if filter_result: ...``
        return self.passed


# ---------------------------------------------------------------------------
# Composition parsing
# ---------------------------------------------------------------------------
_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")


def parse_formula(formula: str) -> List[Tuple[str, float]]:
    """Parse ``"CsPbBr3"`` -> ``[("Cs",1), ("Pb",1), ("Br",3)]``.

    Multiplicity ``""`` means 1. Decimal multiplicities are allowed (alloys).
    """
    if not isinstance(formula, str) or not formula:
        raise ValueError(f"Invalid formula: {formula!r}")
    parts: List[Tuple[str, float]] = []
    for sym, n in _FORMULA_RE.findall(formula):
        if not sym:
            continue
        parts.append((sym, float(n) if n else 1.0))
    if not parts:
        raise ValueError(f"No element symbols found in {formula!r}")
    return parts


def stoichiometry_vector(formula: str) -> List[int]:
    """Integer stoichiometry vector for ``"CsPbBr3"`` -> ``[1,1,3]``.

    Floats round to the nearest integer (raises if rounding error >0.01).
    """
    out: List[int] = []
    for _, n in parse_formula(formula):
        rounded = int(round(n))
        if abs(rounded - n) > 0.01:
            raise ValueError(f"Non-integer multiplicity {n} in {formula}")
        out.append(rounded)
    return out


def hr_window(value: float, hr_percent: float) -> Tuple[float, float]:
    """Hume-Rothery tolerance window around ``value`` at ``hr_percent``%."""
    lo = value * (1 - hr_percent / 100.0)
    hi = value * (1 + hr_percent / 100.0)
    return (min(lo, hi), max(lo, hi))


def within_window(value: float, ref: float, hr_percent: float) -> bool:
    """True iff ``value`` is within ``hr_percent`` of ``ref``."""
    if ref == 0:
        return value == 0
    return abs(value - ref) <= abs(ref) * hr_percent / 100.0


# ---------------------------------------------------------------------------
# A/B/X site classification
# ---------------------------------------------------------------------------
ALKALI = {"Li", "Na", "K", "Rb", "Cs"}
ALKALINE_EARTH = {"Be", "Mg", "Ca", "Sr", "Ba"}
HALIDES = {"F", "Cl", "Br", "I"}
CHALCOGENIDES = {"O", "S", "Se", "Te"}
PNICTOGENS_ANIONIC = {"N", "P", "As"}  # P/As tetrahedral phosphides/arsenides sometimes
HYDRIDE = {"H"}
CARBIDE = {"C"}


def assign_sites(formula: str) -> Dict[str, Tuple[str, int]]:
    """Classify a ternary ABX-class formula into A-site, B-site, X-site.

    Returns ``{"A": (sym, n), "B": (sym, n), "X": (sym, n)}`` where:
      A is an A-site cation (alkali / alkaline-earth / rare-earth)
      X is the anion (halide / chalcogen / N / C / H)
      B is the remaining cation (transition or post-transition metal)

    Raises ``ValueError`` for non-ternary compositions or non-classifiable inputs.

    Intermetallic compositions (no obvious anion) raise ValueError; the caller
    must handle those explicitly (typically by skipping R2/R3/R4/R5/R6).
    """
    elems = parse_formula(formula)
    if len(elems) != 3:
        raise ValueError(f"{formula!r}: site assignment expects exactly 3 elements")

    # A-site candidates: alkali, alkaline earth, rare earth, Y, Sc
    A_CANDIDATES = ALKALI | ALKALINE_EARTH | {
        "Y", "Sc", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd",
        "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Ac", "Th",
    }
    # X-site candidates (anions). Priority order: halide → chalcogen → N → C → H.
    X_PRIORITY = ["F", "Cl", "Br", "I", "O", "S", "Se", "Te", "N", "C", "H"]

    a, b, x = None, None, None
    elem_set = {sym for sym, _ in elems}
    # Pick X by priority
    for cand in X_PRIORITY:
        if cand in elem_set:
            for sym, n in elems:
                if sym == cand:
                    x = (sym, int(round(n)))
                    break
            break
    # Pick A among remaining elements
    for sym, n in elems:
        if x and sym == x[0]:
            continue
        if sym in A_CANDIDATES and a is None:
            a = (sym, int(round(n)))
            break
    # B is whatever's left
    for sym, n in elems:
        if (x and sym == x[0]) or (a and sym == a[0]):
            continue
        b = (sym, int(round(n)))
        break
    if a is None or b is None or x is None:
        raise ValueError(
            f"{formula!r}: could not classify A/B/X sites "
            f"(found {[s for s, _ in elems]})"
        )
    return {"A": a, "B": b, "X": x}
