"""R2 and R3 on explicit site roles.

The original r2_ionic_radii / r3_electronegativity derive A/B/X from the formula
string with assign_sites(), which needs an alkali/alkaline-earth/rare-earth A
cation and exactly one anion. These versions take the site roles as data, so the
same rules also cover:

  * ABX compounds whose cations are both outside the A-site list (ZnSnO3), and
  * mixed-anion compounds, modelled as one cation M and two anions X1, X2.

The decision rules are unchanged: same site-ordered stoichiometry; in the strict
regime the anion identities and the charge of the cation that carries B-type
restrictions must match; each site must lie within HR% of the closest reference
value (base.MATCH_MODE='mean' compares with the per-site mean). For ABX
compounds these functions reproduce r2_ionic_radii / r3_electronegativity.

For MXX compounds no separate charge restriction is needed: with the same
stoichiometry and the same two anions, charge balance fixes the M charge.
"""
from __future__ import annotations

from dataclasses import dataclass
from statistics import mean
from typing import Dict, Iterable, List, Optional

from synthbench.filters import base as _base
from synthbench.filters.base import FilterResult
from synthbench.filters.data_tables import pauling_en, shannon_radii_for_ion, shannon_radius

ROLES = {"ABX": ("A", "B", "X"), "MXX": ("M", "X1", "X2")}
ANION_ROLES = {"ABX": ("X",), "MXX": ("X1", "X2")}
CHARGE_ROLE = {"ABX": "B", "MXX": None}
DEFAULT_CN = {"A": 12, "B": 6, "X": 6, "M": 6, "X1": 6, "X2": 6}


@dataclass
class SiteCompound:
    """One ternary with explicit site roles."""

    formula: str
    model: str                       # "ABX" or "MXX"
    sites: Dict[str, str]            # role -> element
    counts: Dict[str, int]           # role -> reduced count
    ox: Dict[str, int]               # role -> integer charge
    cns: Optional[Dict[str, int]] = None   # role -> coordination number, if known

    @property
    def roles(self):
        return ROLES[self.model]


def _compatible(ref: SiteCompound, cand: SiteCompound) -> bool:
    if ref.model != cand.model:
        return False
    roles = cand.roles
    if any(ref.counts[r] != cand.counts[r] for r in roles):
        return False
    if _base.LOOSE_MATCH:
        return True
    if any(ref.sites[r] != cand.sites[r] for r in ANION_ROLES[cand.model]):
        return False
    charge_role = CHARGE_ROLE[cand.model]
    if charge_role and ref.ox.get(charge_role) != cand.ox[charge_role]:
        return False
    return True


def _site_verdict(cand_vals, ref_vals, roles, hr_percent):
    site_passes, best = {}, {}
    for role in roles:
        if not ref_vals[role]:
            site_passes[role], best[role] = False, None
            continue
        value = cand_vals[role]
        if _base.MATCH_MODE == "mean":
            m = mean(ref_vals[role])
            diff = abs(value - m) / abs(m) * 100.0 if m != 0 else float("inf")
        else:
            diff = min(abs(value - r) / abs(r) * 100.0 for r in ref_vals[role] if r != 0)
        site_passes[role], best[role] = diff <= hr_percent, diff
    return site_passes, best


def r2_sites(cand: SiteCompound, references: Iterable[SiteCompound],
             hr_percent: float) -> FilterResult:
    """Per-site Shannon-radius comparison against compatible references."""
    roles = cand.roles
    cns = cand.cns or {r: DEFAULT_CN[r] for r in roles}
    cand_r: Dict[str, float] = {}
    for role in roles:
        try:
            cand_r[role] = shannon_radius(cand.sites[role], cand.ox[role], cns[role])
        except KeyError as err:
            return FilterResult("R2", cand.formula, False, None,
                                f"missing Shannon radius for {role}-site: {err}")
    if cand.model == "ABX" and _base.SIZE_CONSISTENT and cand_r["A"] < cand_r["B"]:
        return FilterResult("R2", cand.formula, False, hr_percent,
                            "size inversion (r_A < r_B) rejected under SIZE_CONSISTENT")

    ref_r: Dict[str, List[float]] = {r: [] for r in roles}
    for ref in references:
        if not _compatible(ref, cand):
            continue
        for role in roles:
            ox = ref.ox.get(role)
            if ox is None:
                continue
            cn = (ref.cns or {}).get(role)
            try:
                if cn is None:
                    ref_r[role].extend(r for _, r in shannon_radii_for_ion(ref.sites[role], ox))
                else:
                    ref_r[role].append(shannon_radius(ref.sites[role], ox, cn))
            except KeyError:
                continue
    if not any(ref_r[r] for r in roles):
        return FilterResult("R2", cand.formula, False, None,
                            "no compatible references for radii comparison",
                            extras={"candidate_radii": cand_r})
    passes, best = _site_verdict(cand_r, ref_r, roles, hr_percent)
    ok = all(passes.values())
    return FilterResult("R2", cand.formula, ok, hr_percent,
                        "ionic radii within HR window on all sites" if ok else
                        f"ionic radii out of HR window on site(s) {[r for r, p in passes.items() if not p]}",
                        extras={"candidate_radii": cand_r,
                                "best_match_pct_diff_per_site": best, "site_passes": passes})


def r3_sites(cand: SiteCompound, references: Iterable[SiteCompound],
             hr_percent: float) -> FilterResult:
    """Per-site Pauling-electronegativity comparison against compatible references."""
    roles = cand.roles
    cand_en: Dict[str, float] = {}
    for role in roles:
        try:
            cand_en[role] = pauling_en(cand.sites[role])
        except KeyError as err:
            return FilterResult("R3", cand.formula, False, None,
                                f"missing Pauling EN for {role}-site: {err}")
    ref_en: Dict[str, List[float]] = {r: [] for r in roles}
    for ref in references:
        if not _compatible(ref, cand):
            continue
        for role in roles:
            try:
                ref_en[role].append(pauling_en(ref.sites[role]))
            except KeyError:
                pass
    if not any(ref_en[r] for r in roles):
        return FilterResult("R3", cand.formula, False, None,
                            "no compatible references for EN comparison",
                            extras={"candidate_en": cand_en})
    passes, best = _site_verdict(cand_en, ref_en, roles, hr_percent)
    ok = all(passes.values())
    return FilterResult("R3", cand.formula, ok, hr_percent,
                        "EN within HR window on all sites" if ok else
                        f"EN out of HR window on site(s) {[r for r, p in passes.items() if not p]}",
                        extras={"candidate_en": cand_en,
                                "best_match_pct_diff_per_site": best, "site_passes": passes})
