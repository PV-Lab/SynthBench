"""R5 — Goldschmidt tolerance factor.

t = (r_A + r_X) / [sqrt(2) * (r_B + r_X)]

Conventional perovskite-stability window: 0.80 < t < 1.00. (Some authors use
0.75-1.13; this implementation uses the conservative 0.80-1.00 default.)
Widened symmetrically by HR%.

By convention t is defined for ABX3-class compositions. We require the input
composition to have stoichiometry [1, 1, 3]; non-ABX3 compositions fail with
an "out of scope" reason.
"""
from __future__ import annotations

import math
from typing import Dict

from synthbench.filters.base import FilterResult, assign_sites, stoichiometry_vector
from synthbench.filters.data_tables import shannon_radius

T_MIN_BASE = 0.80
T_MAX_BASE = 1.00


def r5_goldschmidt(
    composition: str,
    hr_percent: float,
    oxidation_states: Dict[str, int],
    coordination_numbers: Dict[str, int] = None,
) -> FilterResult:
    """Pass if Goldschmidt t is within the strict ABX3 window (HR does not widen R5)."""
    try:
        sites = assign_sites(composition)
        stoich = stoichiometry_vector(composition)
    except ValueError as err:
        return FilterResult("R5", composition, False, None, str(err))

    if sorted(stoich) != [1, 1, 3]:
        return FilterResult(
            "R5", composition, False, None,
            f"Goldschmidt t defined for ABX3 only; got stoichiometry {stoich}",
            extras={"stoichiometry": stoich},
        )

    a_sym, _ = sites["A"]
    b_sym, _ = sites["B"]
    x_sym, _ = sites["X"]
    coordination_numbers = coordination_numbers or {"A": 12, "B": 6, "X": 6}
    try:
        rA = shannon_radius(a_sym, oxidation_states["A"], coordination_numbers["A"])
        rB = shannon_radius(b_sym, oxidation_states["B"], coordination_numbers["B"])
        rX = shannon_radius(x_sym, oxidation_states["X"], coordination_numbers["X"])
    except KeyError as err:
        return FilterResult("R5", composition, False, None,
                            f"missing Shannon radius: {err}")

    t = (rA + rX) / (math.sqrt(2.0) * (rB + rX))
    # R5 uses the strict geometric window (HR% does not widen it).
    _ = hr_percent
    t_min = T_MIN_BASE
    t_max = T_MAX_BASE
    passed = t_min <= t <= t_max

    return FilterResult(
        "R5", composition, passed, t,
        (f"t = {t:.3f} within window [{t_min:.3f}, {t_max:.3f}]" if passed
         else f"t = {t:.3f} outside window [{t_min:.3f}, {t_max:.3f}]"),
        extras={"r_A": rA, "r_B": rB, "r_X": rX, "t": t,
                "window": (t_min, t_max)},
    )
