"""R4 — Octahedral factor filter.

μ = r_B / r_X, where r_B is the Shannon radius of the B-site cation (CN=6)
and r_X is the Shannon radius of the X-site anion (CN=6).

Conventional perovskite-stability window: 0.414 < μ < 0.732.
The window is strict; HR% does NOT widen R4. (HR% widens only the per-site
comparisons in R2/R3; R4-R6 use their strict published windows.)

This filter applies to any A-B-X composition; it does not require ABX3
stoichiometry. The B-cation oxidation state must be supplied (no automatic
guess).
"""
from __future__ import annotations

from typing import Dict

from synthbench.filters.base import FilterResult, assign_sites
from synthbench.filters.data_tables import shannon_radius

MU_MIN_BASE = 0.414  # strict lower bound (geometric)
MU_MAX_BASE = 0.732  # strict upper bound (geometric)


def r4_octahedral_factor(
    composition: str,
    hr_percent: float,
    oxidation_states: Dict[str, int],
    coordination_numbers: Dict[str, int] = None,
) -> FilterResult:
    """Pass if μ = r_B / r_X is within the strict octahedral window (HR does not widen R4)."""
    try:
        sites = assign_sites(composition)
    except ValueError as err:
        return FilterResult("R4", composition, False, None, str(err))

    b_sym, _ = sites["B"]
    x_sym, _ = sites["X"]
    coordination_numbers = coordination_numbers or {"B": 6, "X": 6}
    try:
        rB = shannon_radius(b_sym, oxidation_states["B"], coordination_numbers["B"])
        rX = shannon_radius(x_sym, oxidation_states["X"], coordination_numbers["X"])
    except KeyError as err:
        return FilterResult("R4", composition, False, None,
                            f"missing Shannon radius: {err}")

    mu = rB / rX
    # R4 uses the strict geometric window; HR% applies only to the
    # Hume-Rothery-style filters (R1, R2, R3), not to physics-derived
    # geometric thresholds. The hr_percent argument is kept in the
    # signature for API uniformity but does not widen the window.
    _ = hr_percent  # explicitly unused
    mu_min = MU_MIN_BASE
    mu_max = MU_MAX_BASE
    passed = mu_min <= mu <= mu_max

    return FilterResult(
        "R4", composition, passed, mu,
        (f"μ = {mu:.3f} within window [{mu_min:.3f}, {mu_max:.3f}]" if passed
         else f"μ = {mu:.3f} outside window [{mu_min:.3f}, {mu_max:.3f}]"),
        extras={"r_B": rB, "r_X": rX, "mu": mu,
                "window": (mu_min, mu_max)},
    )
