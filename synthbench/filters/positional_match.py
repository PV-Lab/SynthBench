"""Positional R1-R3 with reference-derived coordination numbers (grouping study, v2).

Every compound is read in pymatgen's reduced-formula element order (least to
most electronegative) and that order is never changed: position 1 is compared
with position 1, 2 with 2, 3 with 3. There are no site roles.

  R1  another ICSD compound in the pool has the same stoichiometry in the same
      order (the candidate's own formula excluded).
  R2  references: same ordered stoichiometry and the same charge at every
      position; each polymorph is a separate reference and needs a CN for all
      three positions. The candidate's element at each position takes that
      reference's CN (nearest tabulated CN if the exact one is missing) and its
      radius is compared with the reference's radius at its own CN. A reference
      matches if all three positions are within HR%.
  R3  references: same ordered stoichiometry (charges may differ). Pauling
      electronegativity at each position, all three within HR%.

A filter passes if at least one reference matches. The pool is the candidate's
chemistry class (strategy 4) or every ICSD compound (strategy 5). The
candidate's own formula is never a reference (leave-one-out); with ordered
stoichiometry this also removes every reference with the same three elements.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from synthbench.filters.data_tables import pauling_en, shannon_radius_entry

MAX_CN = 24


@dataclass
class PCompound:
    formula: str                       # pymatgen reduced formula
    chem_class: str
    elements: Tuple[str, str, str]     # pymatgen order
    counts: Tuple[int, int, int]
    charges: Tuple[int, int, int]
    cn_variants: List[Optional[Dict[str, int]]] = field(default_factory=list)   # element -> CN


@dataclass
class PMatch:
    passed: Optional[bool]
    closest: Optional[str]
    closest_score: Optional[float]
    n_compared: int
    passing: List[Tuple[str, float]]


_TABLE: Dict[Tuple[str, int], np.ndarray] = {}


def radius_by_cn(element: str, charge: int) -> np.ndarray:
    """Radius at CN 0..MAX_CN using the nearest tabulated CN (ties to the lower CN);
    NaN everywhere if the ion is not tabulated."""
    key = (element, charge)
    if key not in _TABLE:
        arr = np.full(MAX_CN + 1, np.nan)
        try:
            for cn in range(MAX_CN + 1):
                arr[cn] = shannon_radius_entry(element, charge, cn)[1]
        except KeyError:
            pass
        _TABLE[key] = arr
    return _TABLE[key]


class PositionalMatcher:
    def __init__(self, references: List[PCompound], pooled: bool):
        self.pooled = pooled
        groups = defaultdict(list)
        for r in references:
            groups[self._key(r)].append(r)
        self.groups = {}
        for key, refs in groups.items():
            forms = np.array([r.formula for r in refs])
            charges = np.array([r.charges for r in refs], int)
            en = np.array([[self._en(e) for e in r.elements] for r in refs], float)
            rows_ref, rows_cn, rows_rad = [], [], []
            for k, r in enumerate(refs):
                for cns in r.cn_variants:
                    if not cns or any(cns.get(e) is None for e in r.elements):
                        continue                     # no CN for some position: not usable for R2
                    cn = [min(int(cns[e]), MAX_CN) for e in r.elements]
                    rad = [radius_by_cn(e, q)[c] for e, q, c in zip(r.elements, r.charges, cn)]
                    if any(np.isnan(rad)):
                        continue
                    rows_ref.append(k)
                    rows_cn.append(cn)
                    rows_rad.append(rad)
            self.groups[key] = dict(
                forms=forms, charges=charges, en=en,
                row_ref=np.array(rows_ref, int), row_cn=np.array(rows_cn, int).reshape(-1, 3),
                row_rad=np.array(rows_rad, float).reshape(-1, 3))

    @staticmethod
    def _en(element):
        try:
            return pauling_en(element)
        except KeyError:
            return np.nan

    def _key(self, c: PCompound):
        return ("all" if self.pooled else c.chem_class, c.counts)

    @staticmethod
    def _summarise(forms, per_ref, valid, hr) -> PMatch:
        per_ref = np.where(valid, per_ref, np.inf)
        n = int(valid.sum())
        if not n:
            return PMatch(False, None, None, 0, [])
        order = np.argsort(per_ref)
        best = order[0]
        closest = str(forms[best]) if np.isfinite(per_ref[best]) else None
        passing = [(str(forms[i]), float(per_ref[i])) for i in order if per_ref[i] <= hr]
        return PMatch(bool(passing), closest, float(per_ref[best]) if closest else None, n, passing)

    def r3(self, c: PCompound, hr: float) -> PMatch:
        cand = np.array([self._en(e) for e in c.elements])
        if np.isnan(cand).any():
            return PMatch(None, None, None, 0, [])
        g = self.groups.get(self._key(c))
        if g is None:
            return PMatch(False, None, None, 0, [])
        valid = g["forms"] != c.formula
        with np.errstate(invalid="ignore", divide="ignore"):
            d = np.abs(cand[None, :] - g["en"]) / np.abs(g["en"]) * 100.0
        worst = np.where(np.isfinite(d), d, np.inf).max(axis=1)
        return self._summarise(g["forms"], worst, valid, hr)

    def r2(self, c: PCompound, hr: float) -> PMatch:
        tables = [radius_by_cn(e, q) for e, q in zip(c.elements, c.charges)]
        if any(np.isnan(t).all() for t in tables):
            return PMatch(None, None, None, 0, [])           # candidate ion has no Shannon radius
        g = self.groups.get(self._key(c))
        if g is None:
            return PMatch(False, None, None, 0, [])
        valid_ref = (g["forms"] != c.formula) & np.all(g["charges"] == np.array(c.charges), axis=1)
        rows = valid_ref[g["row_ref"]] if len(g["row_ref"]) else np.zeros(0, bool)
        has_row = np.zeros(len(g["forms"]), bool)
        if rows.any():
            cn = g["row_cn"][rows]
            cand = np.stack([tables[p][cn[:, p]] for p in range(3)], axis=1)
            ref = g["row_rad"][rows]
            with np.errstate(invalid="ignore", divide="ignore"):
                worst = np.where(np.isfinite(cand), np.abs(cand - ref) / np.abs(ref) * 100.0, np.inf).max(axis=1)
            per_ref = np.full(len(g["forms"]), np.inf)
            np.minimum.at(per_ref, g["row_ref"][rows], worst)
            has_row[g["row_ref"][rows]] = True
        else:
            per_ref = np.full(len(g["forms"]), np.inf)
        return self._summarise(g["forms"], per_ref, valid_ref & has_row, hr)


def r1(c: PCompound, holders: Dict, pooled: bool) -> Tuple[bool, int]:
    pool = "all" if pooled else c.chem_class
    usable = [f for f in holders.get((pool, c.counts), []) if f != c.formula]
    return bool(usable), len(usable)
