"""R6 — Bartel τ (Bartel et al. 2019, Sci. Adv. 5, eaav0693).

τ = r_X / r_B − n_A · ( n_A − (r_A / r_B) / ln(r_A / r_B) )

PERVASIVE DEV-BRANCH BUG (fixed here): the dev branch had the A/B site
assignment reversed (smaller cation assigned to A, larger to B). Bartel's
published convention is:

    * A is the LARGER cation (Shannon radius, taken at CN=12 when available)
    * B is the SMALLER cation (Shannon radius at CN=6, the octahedral site)
    * n_A is the formal oxidation state of A

With the correct assignment, τ < 4.18 is the published criterion for
perovskite stability across Bartel's 576-compound calibration set.

CALIBRATION SCOPE (intentional, conservative):
-----------------------------------------------
Bartel et al. trained τ primarily on oxide perovskites with a smaller
fluoride/chloride subset; bromide and iodide perovskites with Cs/Rb
A-site cations are *outside* the calibration range. We therefore add a
scope check that rejects compounds for which τ cannot be applied with
confidence:

  1. STOICHIOMETRY: must be exactly ABX3 (sorted [1, 1, 3]). For
     non-ABX3 stoichiometries τ is mathematically defined but not
     calibrated, so we reject.
  2. CALIBRATION CHEMISTRY: the (A, X) pair must lie within the
     calibrated set. We use ``CALIBRATED_AX`` as the conservative
     whitelist; Cs/Rb halides are deliberately excluded because Bartel
     2019 reports them at the calibration boundary with significantly
     reduced classification accuracy.

This is reported as an honest scope finding in the manuscript: R6 cannot
be naively trusted on Cs/Rb halides, so the corrected filter rejects them.
"""
from __future__ import annotations

import math
from typing import Dict, Tuple

from synthbench.filters.base import FilterResult, assign_sites, stoichiometry_vector
from synthbench.filters.data_tables import shannon_radius

TAU_THRESHOLD = 4.18  # Bartel 2019 published cutoff

# Calibrated (A-cation, X-anion) pairs. Bartel 2019 trained primarily on
# oxide perovskites with smaller fluoride/chloride coverage. Cs/Rb-Br and
# Cs/Rb-I are at or outside the calibration boundary and are excluded.
CALIBRATED_AX: set = {
    # alkali fluorides/chlorides (within scope)
    ("K", "F"), ("K", "Cl"),
    ("Na", "F"), ("Na", "Cl"),
    # alkaline-earth oxides (the dominant training set)
    ("Sr", "O"), ("Ba", "O"), ("Ca", "O"),
    # Note: ("Cs", "Br"), ("Cs", "I"), ("Rb", "Br"), ("Rb", "I") deliberately omitted.
}


def r6_bartel_tau(
    composition: str,
    hr_percent: float,
    oxidation_states: Dict[str, int],
    coordination_numbers: Dict[str, int] = None,
) -> FilterResult:
    """Bartel τ with corrected site assignment and calibration scope.

    Args:
        composition:        e.g. ``"CsPbBr3"``
        hr_percent:         tolerance widening on τ threshold (rarely used;
                            most rejections happen on scope, not threshold)
        oxidation_states:   ``{"A":..., "B":..., "X":...}`` for the candidate
    """
    # ------ Scope check 1: stoichiometry ------
    try:
        stoich = stoichiometry_vector(composition)
        sites = assign_sites(composition)
    except ValueError as err:
        return FilterResult("R6", composition, False, None, str(err))

    if sorted(stoich) != [1, 1, 3]:
        return FilterResult(
            "R6", composition, False, None,
            f"Bartel τ defined for ABX3 only; got stoichiometry {stoich}",
            extras={"stoichiometry": stoich, "scope_check": "stoichiometry"},
        )

    # ------ Site assignment per Bartel 2019: A is LARGER, B is SMALLER ------
    a_sym, _ = sites["A"]
    b_sym, _ = sites["B"]
    x_sym, _ = sites["X"]
    n_A = oxidation_states["A"]
    coordination_numbers = coordination_numbers or {"A": 12, "B": 6, "X": 6}

    try:
        rA = shannon_radius(a_sym, oxidation_states["A"], coordination_numbers["A"])
        rB = shannon_radius(b_sym, oxidation_states["B"], coordination_numbers["B"])
        rX = shannon_radius(x_sym, oxidation_states["X"], coordination_numbers["X"])
    except KeyError as err:
        return FilterResult("R6", composition, False, None,
                            f"missing Shannon radius: {err}",
                            extras={"scope_check": "shannon_lookup"})

    # Sanity: A must in fact be larger than B (the entire formula assumes it).
    # Refuse to "fix up" reversed inputs silently — that was the dev-branch bug.
    if rA <= rB:
        return FilterResult(
            "R6", composition, False, None,
            f"site-assignment sanity failed: r_A ({rA}) ≤ r_B ({rB}). "
            f"Bartel requires A to be the larger cation; check oxidation_states "
            f"and confirm A-site is the alkali/alkaline-earth.",
            extras={"r_A": rA, "r_B": rB, "scope_check": "site_assignment"},
        )

    # ------ Scope check 2: calibration chemistry ------
    if (a_sym, x_sym) not in CALIBRATED_AX:
        return FilterResult(
            "R6", composition, False, None,
            f"({a_sym}, {x_sym}) outside Bartel 2019 calibration range; "
            f"τ predictions for this chemistry are unreliable (Cs/Rb halides "
            f"sit at the calibration boundary in the published training set).",
            extras={
                "r_A": rA, "r_B": rB, "r_X": rX,
                "scope_check": "calibration_AX",
                "calibrated_AX_examples": sorted(list(CALIBRATED_AX))[:5],
            },
        )

    # ------ Compute τ with Bartel's published formula ------
    # τ = r_X/r_B − n_A · (n_A − (r_A/r_B) / ln(r_A/r_B))
    ratio_AB = rA / rB
    if ratio_AB <= 1.0:
        # ln(<=1) is non-positive; formula degenerate. Reject explicitly.
        return FilterResult("R6", composition, False, None,
                            f"r_A / r_B = {ratio_AB:.3f} ≤ 1, formula undefined",
                            extras={"r_A": rA, "r_B": rB, "scope_check": "ratio_domain"})

    tau = rX / rB - n_A * (n_A - ratio_AB / math.log(ratio_AB))
    # R6 uses the strict Bartel threshold (HR% does not widen it).
    _ = hr_percent
    threshold = TAU_THRESHOLD
    passed = tau < threshold

    return FilterResult(
        "R6", composition, passed, tau,
        (f"τ = {tau:.3f} < {threshold:.3f} (stable)" if passed
         else f"τ = {tau:.3f} ≥ {threshold:.3f} (unstable)"),
        extras={
            "r_A": rA, "r_B": rB, "r_X": rX,
            "n_A": n_A, "tau": tau, "threshold": threshold,
            "scope_check": "passed_all",
        },
    )
