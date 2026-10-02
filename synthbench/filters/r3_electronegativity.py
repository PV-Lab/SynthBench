"""R3 — Electronegativity (Pauling) filter.

For each site (A, B, X), compare the candidate's Pauling EN to the closest
reference EN among compounds with the **same stoichiometry** (the any-analog
rule). PASS if each site is within HR%.
"""
from __future__ import annotations

from statistics import mean
from typing import Dict, Iterable, List

from synthbench.filters.base import FilterResult, assign_sites, stoichiometry_vector, within_window
from synthbench.filters.data_tables import pauling_en
from synthbench.filters.r2_ionic_radii import ReferenceCompound


def _reference_en_by_stoich(
    references: Iterable[ReferenceCompound],
    target_stoich: List[int],
    target_x_symbol: str,
    target_b_charge: int,
) -> Dict[str, List[float]]:
    en_by_site: Dict[str, List[float]] = {"A": [], "B": [], "X": []}
    from synthbench.filters import base as _base
    for ref in references:
        if list(ref.stoichiometry) != list(target_stoich):
            continue
        try:
            sites = assign_sites(ref.formula)
        except Exception:
            continue
        if not _base.LOOSE_MATCH:
            x_sym, _ = sites["X"]
            if x_sym != target_x_symbol:
                continue
            if ref.oxidation_states.get("B") != target_b_charge:
                continue
        for site_name in ("A", "B", "X"):
            sym, _ = sites[site_name]
            try:
                en_by_site[site_name].append(pauling_en(sym))
            except KeyError:
                pass
    return en_by_site


def r3_electronegativity(
    composition: str,
    hr_percent: float,
    reference_compounds: Iterable[ReferenceCompound],
    oxidation_states: Dict[str, int] = None,
) -> FilterResult:
    """Pass if Pauling EN per site is within HR% of its closest reference EN
    (any-analog rule).

    ``oxidation_states`` is required so we can restrict the reference set to
    compounds with the same B-site oxidation state (and same X-anion identity).
    The B-site charge is not required to be positive.
    """
    try:
        sites = assign_sites(composition)
        cand_stoich = stoichiometry_vector(composition)
    except ValueError as err:
        return FilterResult("R3", composition, False, None, str(err))

    if oxidation_states is None:
        return FilterResult(
            "R3", composition, False, None,
            "R3 requires oxidation_states to restrict reference set by B-charge",
        )

    cand_en: Dict[str, float] = {}
    for site_name in ("A", "B", "X"):
        sym, _ = sites[site_name]
        try:
            cand_en[site_name] = pauling_en(sym)
        except KeyError as err:
            return FilterResult(
                "R3", composition, False, None,
                f"missing Pauling EN for {site_name}-site: {err}",
            )

    x_sym, _ = sites["X"]
    ref_en = _reference_en_by_stoich(
        reference_compounds, cand_stoich,
        target_x_symbol=x_sym,
        target_b_charge=oxidation_states["B"],
    )
    if not any(ref_en[s] for s in ("A", "B", "X")):
        return FilterResult(
            "R3", composition, False, None,
            f"no references at stoichiometry {cand_stoich} for EN comparison",
            extras={"candidate_en": cand_en},
        )

    # Site-matching rule shared with R2 (MATCH_MODE lives in base)
    from synthbench.filters import base as _base
    site_passes = {}
    site_match_pct = {}
    for site_name in ("A", "B", "X"):
        if not ref_en[site_name]:
            site_passes[site_name] = False
            site_match_pct[site_name] = None
            continue
        cand_e = cand_en[site_name]
        if _base.MATCH_MODE == "mean":
            m = mean(ref_en[site_name])
            best_diff_pct = abs(cand_e - m) / abs(m) * 100.0 if m != 0 else float("inf")
        else:
            best_diff_pct = min(
                abs(cand_e - e) / abs(e) * 100.0 for e in ref_en[site_name] if e != 0
            )
        site_passes[site_name] = best_diff_pct <= hr_percent
        site_match_pct[site_name] = best_diff_pct

    overall = all(site_passes.values())
    return FilterResult(
        "R3", composition, overall, hr_percent,
        ("EN within HR window on all sites" if overall
         else f"EN out of HR window on site(s) "
              f"{[s for s, p in site_passes.items() if not p]}"),
        extras={
            "candidate_en": cand_en,
            "best_match_pct_diff_per_site": site_match_pct,
            "site_passes": site_passes,
        },
    )
