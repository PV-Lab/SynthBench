"""Order-free R2 and R3 (exploratory): match on stoichiometry only.

No chemistry classes, no site roles, no anion-identity or charge restriction.
A reference is compared with a candidate when their *sorted* stoichiometries
match (CsPbBr3 = 1:1:3 is compared with every ternary whose counts are
{1, 1, 3}). The comparison is compound to compound:

  * The candidate's elements are paired with the reference's elements that have
    the same stoichiometric count; where counts tie, every pairing is tried.
  * R2: each paired element's Shannon radius, at its own oxidation state and
    coordination number, must be within HR% of the reference's.
    R3: the same with Pauling electronegativity.
  * A reference passes if all three elements pass under some pairing. The
    candidate passes if any reference passes.

Nothing else is filtered beforehand: a reference whose oxidation states or
coordination numbers differ simply gives different radii and fails; a cation
paired with an anion fails the same way.

Candidate radii use the Shannon table's element default CN (coord_number=None:
CN 12 for +1/+2 alkali and alkaline-earth ions, CN 6 otherwise), because
compounds absent from ICSD have no cached structures. Reference radii use the
polymorph CN of the element when known (one row per polymorph); when unknown,
every tabulated radius of the ion is an option and any of them may match.

Leave-one-out: references with the candidate's own formula are excluded.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from itertools import permutations
from typing import Dict, List, Optional, Tuple

import numpy as np

from synthbench.filters.data_tables import pauling_en, shannon_radii_for_ion, shannon_radius


@dataclass
class Ion:
    element: str
    count: int
    charge: int


@dataclass
class UnorderedCompound:
    formula: str
    ions: List[Ion]                                   # any order
    cn_variants: List[Optional[Dict[str, int]]] = field(default_factory=lambda: [None])

    @property
    def key(self) -> Tuple[int, ...]:
        return tuple(sorted(i.count for i in self.ions))

    def sorted_ions(self) -> List[Ion]:
        return sorted(self.ions, key=lambda i: (i.count, i.element))


def _pairings(counts: Tuple[int, ...]):
    """Permutations of positions that keep each position's count."""
    n = len(counts)
    return [p for p in permutations(range(n)) if all(counts[p[i]] == counts[i] for i in range(n))]


class UnorderedIndex:
    """References grouped by sorted stoichiometry, stored as arrays per group.

    radius options: (n_rows, 3, k) padded with NaN; one row per reference polymorph.
    electronegativity: (n_refs, 3); one row per reference formula.
    Positions follow each reference's ions sorted by (count, element).
    """

    def __init__(self, references: List[UnorderedCompound]):
        rad_rows, rad_forms = defaultdict(list), defaultdict(list)
        en_rows, en_forms = defaultdict(list), defaultdict(list)
        for ref in references:
            ions = ref.sorted_ions()
            try:
                en_rows[ref.key].append([pauling_en(i.element) for i in ions])
                en_forms[ref.key].append(ref.formula)
            except KeyError:
                pass
            for cns in ref.cn_variants:
                row = []
                for ion in ions:
                    cn = (cns or {}).get(ion.element)
                    try:
                        opts = ([shannon_radius(ion.element, ion.charge, cn)] if cn is not None
                                else [r for _, r in shannon_radii_for_ion(ion.element, ion.charge)])
                    except KeyError:
                        opts = []
                    row.append(opts)
                rad_rows[ref.key].append(row)
                rad_forms[ref.key].append(ref.formula)
        self._rad = {}
        for key, rows in rad_rows.items():
            k = max(1, max(len(o) for row in rows for o in row))
            arr = np.full((len(rows), 3, k), np.nan)
            for r, row in enumerate(rows):
                for p, opts in enumerate(row):
                    arr[r, p, :len(opts)] = opts
            self._rad[key] = (arr, np.array(rad_forms[key]))
        self._en = {key: (np.array(rows, float), np.array(en_forms[key]))
                    for key, rows in en_rows.items()}

    @staticmethod
    def _passes(ok: np.ndarray, key) -> np.ndarray:
        """ok[r, i, j]: candidate position i matches reference position j in row r."""
        n = ok.shape[1]
        out = np.zeros(ok.shape[0], bool)
        for p in _pairings(key):
            out |= np.all(np.stack([ok[:, i, p[i]] for i in range(n)], axis=1), axis=1)
        return out

    def _within(self, cand_vals: np.ndarray, ref_vals: np.ndarray, hr: float) -> np.ndarray:
        # cand_vals (3,), ref_vals (rows, 3, k) -> ok (rows, 3, 3)
        c = cand_vals[None, :, None, None]
        r = ref_vals[:, None, :, :]
        with np.errstate(invalid='ignore', divide='ignore'):
            close = np.abs(c - r) / np.abs(r) * 100.0 <= hr
        return np.nan_to_num(close, nan=False).astype(bool).any(axis=3)

    def _check(self, table, cand: UnorderedCompound, values: List[float], hr: float,
               exclude: Optional[str]) -> bool:
        entry = table.get(cand.key)
        if entry is None:
            return False
        arr, forms = entry
        if exclude is not None:
            keep = forms != exclude
            arr = arr[keep]
        if not len(arr):
            return False
        if arr.ndim == 2:
            arr = arr[:, :, None]
        ok = self._within(np.array(values, float), arr, hr)
        return bool(self._passes(ok, cand.key).any())

    def r2(self, cand: UnorderedCompound, hr: float, exclude: str = None) -> Optional[bool]:
        """None when a candidate ion has no Shannon radius."""
        try:
            values = [shannon_radius(i.element, i.charge, None) for i in cand.sorted_ions()]
        except KeyError:
            return None
        return self._check(self._rad, cand, values, hr, exclude)

    def r3(self, cand: UnorderedCompound, hr: float, exclude: str = None) -> Optional[bool]:
        try:
            values = [pauling_en(i.element) for i in cand.sorted_ions()]
        except KeyError:
            return None
        return self._check(self._en, cand, values, hr, exclude)
