"""R2 — Ionic radii filter (Hume-Rothery type).

For each site (A, B, X) of an ABX-class ternary composition, compare the
Shannon ionic radius of the candidate's site occupant against the closest ionic
radius among compounds with the **same stoichiometry** in the reference set.
PASS if each site is within HR% of its nearest reference (the any-analog rule;
base.MATCH_MODE selects a per-site mean as an alternative).

This mirrors the Hume-Rothery substitutional-tolerance rule (within ~15% in
atomic size for solid solution) generalized to multi-site substitution.
"""
from __future__ import annotations

from statistics import mean
from typing import Dict, Iterable, List, Tuple

from synthbench.filters import base as _base
from synthbench.filters.base import FilterResult, assign_sites, stoichiometry_vector, within_window
from synthbench.filters.data_tables import shannon_radii_for_ion, shannon_radius


def _reference_radii_by_stoich(
    references: Iterable["ReferenceCompound"],
    target_stoich: List[int],
    target_x_symbol: str,
    target_b_charge: int,
) -> Dict[str, List[float]]:
    """Collect Shannon radii by site over references with matching stoich,
    same X-anion identity, and same B-site oxidation state.

    The chemistry restriction keeps each per-site reference list within one
    bonding environment (e.g. a single halide species), so a candidate is
    judged against genuine analogs rather than radii mixed across incompatible
    chemistries.
    """
    radii_by_site: Dict[str, List[float]] = {"A": [], "B": [], "X": []}
    for ref in references:
        if list(ref.stoichiometry) != list(target_stoich):
            continue
        try:
            sites = assign_sites(ref.formula)
        except Exception:
            continue
        # Restrict to references with the same X-anion identity and B-site
        # oxidation state unless the looser regime relaxes both.
        if not _base.LOOSE_MATCH:
            x_sym, _ = sites["X"]
            if x_sym != target_x_symbol:
                continue
            if ref.oxidation_states.get("B") != target_b_charge:
                continue
        for site_name in ("A", "B", "X"):
            sym, _ = sites[site_name]
            ox = ref.oxidation_states.get(site_name)
            if ox is None:
                continue
            try:
                ref_cn = ((ref.coordination_numbers or {}).get(site_name)
                          if hasattr(ref, "coordination_numbers") else None)
                if ref_cn is None:
                    radii_by_site[site_name].extend(
                        radius for _, radius in shannon_radii_for_ion(sym, ox)
                    )
                else:
                    radii_by_site[site_name].append(
                        shannon_radius(sym, ox, ref_cn)
                    )
            except KeyError:
                continue
    return radii_by_site


class ReferenceCompound:
    """Reference compound used by R2/R3 — a known ternary in the chemistry space."""

    __slots__ = ("formula", "stoichiometry", "oxidation_states", "coordination_numbers")

    def __init__(
        self,
        formula: str,
        stoichiometry: List[int],
        oxidation_states: Dict[str, int],
        coordination_numbers: Dict[str, int] = None,
    ):
        self.formula = formula
        self.stoichiometry = stoichiometry
        self.oxidation_states = oxidation_states  # e.g. {"A": 1, "B": 2, "X": -1}
        self.coordination_numbers = coordination_numbers


def r2_ionic_radii(
    composition: str,
    hr_percent: float,
    reference_compounds: Iterable[ReferenceCompound],
    oxidation_states: Dict[str, int],
    coordination_numbers: Dict[str, int] = None,
) -> FilterResult:
    """Pass if each site radius is within HR% of its closest reference (any-analog
    rule; base.MATCH_MODE='mean' compares to the per-site mean instead).

    Args:
        composition:        ``"CsPbBr3"``-style formula
        hr_percent:         Hume-Rothery tolerance percent
        reference_compounds: iterable of :class:`ReferenceCompound`
        oxidation_states:   ``{"A": +1, "B": +2, "X": -1}`` for the candidate
    """
    try:
        sites = assign_sites(composition)
        cand_stoich = stoichiometry_vector(composition)
    except ValueError as err:
        return FilterResult("R2", composition, False, None, str(err))

    cand_radii: Dict[str, float] = {}
    coordination_numbers = coordination_numbers or {"A": 12, "B": 6, "X": 6}
    for site_name in ("A", "B", "X"):
        sym, _ = sites[site_name]
        try:
            cand_radii[site_name] = shannon_radius(
                sym, oxidation_states[site_name], coordination_numbers[site_name]
            )
        except KeyError as err:
            return FilterResult(
                "R2", composition, False, None,
                f"missing Shannon radius for {site_name}-site: {err}",
            )

    if _base.SIZE_CONSISTENT and cand_radii["A"] < cand_radii["B"]:
        return FilterResult("R2", composition, False, hr_percent,
                            "size inversion (r_A < r_B) rejected under SIZE_CONSISTENT")

    x_sym, _ = sites["X"]
    ref_radii = _reference_radii_by_stoich(
        reference_compounds, cand_stoich,
        target_x_symbol=x_sym,
        target_b_charge=oxidation_states["B"],
    )

    # Require at least one reference compound at this stoichiometry
    if not any(ref_radii[s] for s in ("A", "B", "X")):
        return FilterResult(
            "R2", composition, False, None,
            f"no references at stoichiometry {cand_stoich} for radii comparison",
            extras={"candidate_radii": cand_radii},
        )

    # Per-site "any-reference-match" rule: pass site S if the candidate's
    # S-radius is within HR% of ANY reference's S-radius. This is the
    # correct Hume-Rothery semantics — substitutability is judged pairwise
    # against known compounds, not against a pooled site mean (which would
    # mix chemically distinct B cations like Sb3+ and Bi3+).
    site_passes = {}
    site_match_refs = {}
    for site_name in ("A", "B", "X"):
        if not ref_radii[site_name]:
            site_passes[site_name] = False
            site_match_refs[site_name] = None
            continue
        cand_r = cand_radii[site_name]
        if _base.MATCH_MODE == "mean":
            m = mean(ref_radii[site_name])
            best_diff_pct = abs(cand_r - m) / abs(m) * 100.0 if m != 0 else float("inf")
        else:
            best_diff_pct = min(
                abs(cand_r - r) / abs(r) * 100.0 for r in ref_radii[site_name] if r != 0
            )
        site_passes[site_name] = best_diff_pct <= hr_percent
        site_match_refs[site_name] = best_diff_pct

    overall = all(site_passes.values())
    return FilterResult(
        "R2", composition, overall, hr_percent,
        ("ionic radii within HR window on all sites" if overall
         else f"ionic radii out of HR window on site(s) "
              f"{[s for s, p in site_passes.items() if not p]}"),
        extras={
            "candidate_radii": cand_radii,
            "best_match_pct_diff_per_site": site_match_refs,
            "site_passes": site_passes,
        },
    )
