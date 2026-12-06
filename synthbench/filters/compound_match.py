"""Compound-to-compound R1-R3 with reference recording (grouping-strategy study).

A reference supports a candidate only if one reference matches all three
sites (or element slots) within HR%. References that share all three elements
with the candidate are excluded (same chemical system; this also removes the
candidate's own formula), so a supporting reference shares at most two elements.

Two groupings are implemented:

  "classes"  (strategy 4) references come from the candidate's chemistry class;
             sites follow the extended list's roles (A/B/X or M/X1/X2) and
             stoichiometry must match in site order; strict regime: same anion
             element(s) and, for A/B/X, the same B-site charge. Candidate radii
             use the role default CN (A 12, others 6).
  "none"     (strategy 5) one pool; sorted stoichiometry must match; elements are
             paired by stoichiometric count (ties: every pairing tried); no
             anion or charge restriction. Candidate radii use the element
             default CN of the Shannon table.

Reference radii use each polymorph's CN for that element when known, otherwise
every tabulated radius of the ion (any may match). For each candidate and
filter the result records: pass/fail, the closest reference (smallest worst-site
% difference, recorded even on a fail), the number of references compared and
passing, and every passing reference with its score.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import permutations
from typing import Dict, List, Optional, Tuple

import numpy as np

from synthbench.filters.data_tables import pauling_en, shannon_radii_for_ion, shannon_radius

ROLE_CN = {"A": 12, "B": 6, "X": 6, "M": 6, "X1": 6, "X2": 6}
ANION_ROLES = {"ABX": ("X",), "MXX": ("X1", "X2")}


@dataclass
class Slot:
    role: str
    element: str
    count: int
    charge: int


@dataclass
class Compound:
    formula: str
    model: str
    chem_class: str
    slots: List[Slot]                      # role order (A,B,X or M,X1,X2)
    cn_variants: Optional[List[Optional[Dict[str, int]]]] = None   # element -> CN, per polymorph

    @property
    def elset(self):
        return frozenset(s.element for s in self.slots)


@dataclass
class Match:
    passed: Optional[bool]
    closest: Optional[str]
    closest_score: Optional[float]
    n_compared: int
    passing: List[Tuple[str, float]]       # (reference formula, worst-site % difference)


def _order(c: Compound, grouping: str) -> List[Slot]:
    return c.slots if grouping == "classes" else sorted(c.slots, key=lambda s: (s.count, s.element))


def _key(c: Compound, grouping: str):
    if grouping == "classes":
        return (c.chem_class, c.model, tuple(s.count for s in c.slots))
    return tuple(sorted(s.count for s in c.slots))


def _pairings(counts):
    n = len(counts)
    return [p for p in permutations(range(n)) if all(counts[p[i]] == counts[i] for i in range(n))]


class Matcher:
    def __init__(self, references: List[Compound], grouping: str):
        assert grouping in ("classes", "none")
        self.grouping = grouping
        groups = defaultdict(list)
        for r in references:
            groups[_key(r, grouping)].append(r)
        self.groups = {}
        for key, refs in groups.items():
            forms = np.array([r.formula for r in refs])
            elsets = [r.elset for r in refs]
            anions = [tuple(s.element for s in r.slots if s.role in ANION_ROLES[r.model]) for r in refs]
            bq = np.array([next((s.charge for s in r.slots if s.role == "B"), 0) for r in refs])
            en = np.full((len(refs), 3), np.nan)
            rad_rows, rad_ref = [], []
            for k, r in enumerate(refs):
                slots = _order(r, grouping)
                for j, s in enumerate(slots):
                    try:
                        en[k, j] = pauling_en(s.element)
                    except KeyError:
                        pass
                for cns in (r.cn_variants or [None]):
                    row = []
                    for s in slots:
                        cn = (cns or {}).get(s.element)
                        try:
                            opts = ([shannon_radius(s.element, s.charge, cn)] if cn is not None
                                    else [v for _, v in shannon_radii_for_ion(s.element, s.charge)])
                        except KeyError:
                            opts = []
                        row.append(opts)
                    rad_rows.append(row)
                    rad_ref.append(k)
            kmax = max([1] + [len(o) for row in rad_rows for o in row])
            rad = np.full((len(rad_rows), 3, kmax), np.nan)
            for i, row in enumerate(rad_rows):
                for j, opts in enumerate(row):
                    rad[i, j, :len(opts)] = opts
            self.groups[key] = dict(forms=forms, elsets=elsets, anions=anions, bq=bq, en=en,
                                    rad=rad, rad_ref=np.array(rad_ref, int))

    def _mask(self, g, c: Compound) -> np.ndarray:
        keep = np.array([es != c.elset for es in g["elsets"]], bool)
        if self.grouping == "classes":
            anions = tuple(s.element for s in c.slots if s.role in ANION_ROLES[c.model])
            keep &= np.array([a == anions for a in g["anions"]], bool)
            if c.model == "ABX":
                b = next(s.charge for s in c.slots if s.role == "B")
                keep &= g["bq"] == b
        return keep

    def _score(self, cand_vals: np.ndarray, ref_vals: np.ndarray, counts) -> np.ndarray:
        """Worst-slot % difference per reference row under the best pairing.

        cand_vals (3,), ref_vals (rows, 3, k) -> (rows,)"""
        with np.errstate(invalid="ignore", divide="ignore"):
            d = np.abs(cand_vals[None, :, None, None] - ref_vals[:, None, :, :]) \
                / np.abs(ref_vals[:, None, :, :]) * 100.0
        d = np.where(np.isfinite(d), d, np.inf).min(axis=3)            # (rows, cand slot, ref slot)
        pairs = [tuple(range(3))] if self.grouping == "classes" else _pairings(counts)
        best = np.full(d.shape[0], np.inf)
        for p in pairs:
            best = np.minimum(best, np.max(np.stack([d[:, i, p[i]] for i in range(3)], axis=1), axis=1))
        return best

    def match(self, c: Compound, fid: str, hr: float) -> Match:
        slots = _order(c, self.grouping)
        try:
            if fid == "R2":
                cand = np.array([shannon_radius(s.element, s.charge,
                                                ROLE_CN[s.role] if self.grouping == "classes" else None)
                                 for s in slots])
            else:
                cand = np.array([pauling_en(s.element) for s in slots])
        except KeyError:
            return Match(None, None, None, 0, [])
        g = self.groups.get(_key(c, self.grouping))
        if g is None:
            return Match(False, None, None, 0, [])
        keep = self._mask(g, c)
        n_compared = int(keep.sum())
        if not n_compared:
            return Match(False, None, None, 0, [])
        counts = tuple(s.count for s in slots)
        if fid == "R2":
            rows = keep[g["rad_ref"]]
            score_rows = self._score(cand, g["rad"][rows], counts)
            per_ref = np.full(len(g["forms"]), np.inf)
            np.minimum.at(per_ref, g["rad_ref"][rows], score_rows)
        else:
            per_ref = np.full(len(g["forms"]), np.inf)
            per_ref[keep] = self._score(cand, g["en"][keep][:, :, None], counts)
        per_ref[~keep] = np.inf
        # one entry per formula (polymorph rows already folded; formulas are unique per group)
        order = np.argsort(per_ref)
        best_i = order[0]
        closest = g["forms"][best_i] if np.isfinite(per_ref[best_i]) else None
        closest_score = float(per_ref[best_i]) if closest is not None else None
        passing = [(str(g["forms"][i]), float(per_ref[i])) for i in order if per_ref[i] <= hr]
        return Match(bool(passing), closest, closest_score, n_compared, passing)


def r1_match(c: Compound, holders: Dict, grouping: str) -> Tuple[bool, int]:
    """R1: another ICSD-positive compound with the same sorted stoichiometry in the
    pool, sharing at most two elements with the candidate."""
    pool = c.chem_class if grouping == "classes" else "all"
    key = tuple(sorted(s.count for s in c.slots))
    usable = [f for f, es in holders.get(pool, {}).get(key, []) if es != c.elset]
    return bool(usable), len(usable)
