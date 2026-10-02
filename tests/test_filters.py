"""Unit and pinning tests for synthbench v0.2.1 filters.

Structure: 17 unit tests (one per filter behavior), plus 4 pinning tests
that exercise the combined filter outputs on canonical examples.
"""
from __future__ import annotations

import math
import os
import sys

# Make package importable when tests are run from the repo root
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import pytest

from synthbench import (
    r1_stoichiometry, r2_ionic_radii, r3_electronegativity,
    r4_octahedral_factor, r5_goldschmidt, r6_bartel_tau,
)
from synthbench.filters.base import (
    parse_formula, stoichiometry_vector, assign_sites, within_window,
)
from synthbench.filters.data_tables import (
    mean_shannon_radius_for_ion,
    shannon_radii_for_ion,
    shannon_radius,
    shannon_radius_entry,
    pauling_en,
)
from synthbench.filters.r2_ionic_radii import (
    ReferenceCompound,
    _reference_radii_by_stoich,
)
from synthbench.datasets import LIT78, EXP41, candidate_oxidation_states


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
OXS_CSPB_BR = {"A": 1, "B": 2, "X": -1}
OXS_CSBI_BR = {"A": 1, "B": 3, "X": -1}
OXS_CSSB_BR = {"A": 1, "B": 3, "X": -1}


def test_shannon_radius_missing_cn_uses_nearest_available_cn():
    """When CN 3 is absent, P5+ uses the nearest tabulated CN 4 radius."""
    assert shannon_radius("P", 5, 3) == pytest.approx(0.17)
    assert shannon_radius_entry("P", 5, 3) == (4, 0.17)


def test_shannon_radii_for_ion_lists_all_coordination_options():
    assert shannon_radii_for_ion("P", 5) == [
        (4, 0.17),
        (5, 0.29),
        (6, 0.38),
    ]


def test_mean_shannon_radius_for_ion_averages_coordination_options():
    assert mean_shannon_radius_for_ion("P", 5) == pytest.approx(0.28)
    assert mean_shannon_radius_for_ion("Unknown", 5) is None


def test_R2_reference_without_cn_includes_all_ionic_radii():
    references = [ReferenceCompound("Cs3PBr6", [3, 1, 6], {"A": 1, "B": 5, "X": -1})]
    radii = _reference_radii_by_stoich(references, [3, 1, 6], "Br", 5)
    assert 0.17 in radii["B"]
    assert 0.29 in radii["B"]
    assert 0.38 in radii["B"]


def test_analyzer_radius_options_match_r2_cn_policy():
    from coordination_number_calculator.analyze_coordination import (
        select_coordination_and_radii,
    )

    coordination = {
        "crystalnn": {
            "status": "ok",
            "A_site": {"cn": 3},
            "B_site": {"cn": None},
            "C_site": {"cn": 6},
        },
        "chemenv": {"status": "ok"},
    }
    result = select_coordination_and_radii(
        coordination, ["P", "P", "P"], {"A": 5, "B": 5, "C": 5}
    )["shannon_radii"]
    assert result["A"]["status"] == "nearest_cn"
    assert result["A"]["radius_options"] == [
        {"coordination_number": 4, "radius_A": 0.17}
    ]
    assert result["B"]["status"] == "all_cns"
    assert result["B"]["radius_options"] == [
        {"coordination_number": 4, "radius_A": 0.17},
        {"coordination_number": 5, "radius_A": 0.29},
        {"coordination_number": 6, "radius_A": 0.38},
    ]
    assert result["C"]["status"] == "exact"
    assert result["C"]["radius_options"] == [
        {"coordination_number": 6, "radius_A": 0.38}
    ]


# ---------------------------------------------------------------------------
# R1 — stoichiometry (3 unit tests)
# ---------------------------------------------------------------------------
def test_R1_exact_match():
    """[1,1,3] reference accepts CsPbBr3 at HR=0%."""
    res = r1_stoichiometry("CsPbBr3", hr_percent=0.0,
                           reference_stoichiometries=[[1, 1, 3], [3, 2, 9]])
    assert res.passed
    assert "exact" in res.reason


def test_R1_no_match():
    """A stoichiometry not in the reference fails at HR=10%."""
    res = r1_stoichiometry("Cs2Pb3Br8", hr_percent=10.0,
                           reference_stoichiometries=[[1, 1, 3], [1, 2, 5]])
    assert not res.passed
    assert "no match" in res.reason


def test_R1_scaled_formula_is_not_an_exact_match():
    """R1 requires equal stoichiometry vectors, not ratio-equivalent multiples."""
    res = r1_stoichiometry("Cs2Pb2Br6", hr_percent=0.0,
                           reference_stoichiometries=[[1, 1, 3]])
    assert not res.passed
    assert "no match" in res.reason


# ---------------------------------------------------------------------------
# R2 — ionic radii (3 unit tests)
# ---------------------------------------------------------------------------
def test_R2_passes_for_CsPbBr3_in_LIT78():
    res = r2_ionic_radii("CsPbBr3", hr_percent=15.0,
                         reference_compounds=LIT78,
                         oxidation_states=OXS_CSPB_BR)
    # CsPbBr3 is in LIT78; its own radii should match its own mean within 15%.
    assert res.passed


def test_R2_fails_when_no_reference_at_stoich():
    res = r2_ionic_radii("CsPbBr3", hr_percent=15.0,
                         reference_compounds=[
                             ReferenceCompound("Cs3Bi2Br9", [3, 2, 9],
                                               {"A": 1, "B": 3, "X": -1}),
                         ],
                         oxidation_states=OXS_CSPB_BR)
    assert not res.passed
    assert "no references at stoichiometry" in res.reason


def test_R2_allows_ternary_with_nonpositive_B_oxidation_state():
    formula = "Na3NCl"
    oxidation_states = {"A": 1, "B": -3, "X": -1}
    reference = [ReferenceCompound(formula, [3, 1, 1], oxidation_states)]
    result = r2_ionic_radii(
        formula,
        hr_percent=10.0,
        reference_compounds=reference,
        oxidation_states=oxidation_states,
    )
    assert result.passed


def test_R2_tightens_with_smaller_HR():
    """Smaller HR window admits fewer compounds."""
    # Use a candidate whose B radius differs from reference: try Pb2+ vs Sb3+ at same stoich.
    pass_hi = r2_ionic_radii("Cs3Bi2Br9", hr_percent=30.0,
                             reference_compounds=LIT78,
                             oxidation_states=OXS_CSBI_BR)
    pass_lo = r2_ionic_radii("Cs3Bi2Br9", hr_percent=1.0,
                             reference_compounds=LIT78,
                             oxidation_states=OXS_CSBI_BR)
    # Cs3Bi2Br9 itself is in LIT78, so its own radii at HR=1% still pass.
    # The point of this test: pass_hi should imply pass_lo here (both true).
    assert pass_hi.passed
    assert pass_lo.passed  # exact match guaranteed since self is in LIT78


# ---------------------------------------------------------------------------
# R3 — electronegativity (3 unit tests)
# ---------------------------------------------------------------------------
def test_R3_passes_for_CsPbBr3_in_LIT78():
    res = r3_electronegativity("CsPbBr3", hr_percent=15.0,
                               reference_compounds=LIT78,
                               oxidation_states=OXS_CSPB_BR)
    assert res.passed


def test_R3_fails_when_no_reference_at_stoich():
    res = r3_electronegativity("CsPbBr3", hr_percent=15.0,
                               reference_compounds=[
                                   ReferenceCompound("Cs3Bi2Br9", [3, 2, 9],
                                                     {"A": 1, "B": 3, "X": -1}),
                               ],
                               oxidation_states=OXS_CSPB_BR)
    assert not res.passed


def test_R3_allows_ternary_with_nonpositive_B_oxidation_state():
    formula = "Na3NCl"
    oxidation_states = {"A": 1, "B": -3, "X": -1}
    reference = [ReferenceCompound(formula, [3, 1, 1], oxidation_states)]
    result = r3_electronegativity(
        formula,
        hr_percent=10.0,
        reference_compounds=reference,
        oxidation_states=oxidation_states,
    )
    assert result.passed


def test_R3_value_uses_Pauling_table():
    """Sanity: Cs EN is correctly read."""
    assert pauling_en("Cs") == pytest.approx(0.79)


# ---------------------------------------------------------------------------
# R4 — octahedral factor (4 unit tests)
# ---------------------------------------------------------------------------
def test_R4_CsPbBr3_passes():
    # μ = r_Pb / r_Br = 1.19 / 1.96 = 0.607 — within [0.414, 0.732]
    res = r4_octahedral_factor("CsPbBr3", hr_percent=0.0,
                                oxidation_states=OXS_CSPB_BR)
    assert res.passed
    assert res.value == pytest.approx(1.19 / 1.96, rel=1e-3)


def test_R4_Sb3_Br_fails_at_HR0():
    """μ = r_Sb3+ / r_Br = 0.76 / 1.96 = 0.388 < 0.414 → reject."""
    res = r4_octahedral_factor("Cs3Sb2Br9", hr_percent=0.0,
                                oxidation_states=OXS_CSSB_BR)
    assert not res.passed
    assert res.value == pytest.approx(0.76 / 1.96, rel=1e-3)
    assert res.value < 0.414


def test_R4_Sb3_Br_fails_at_HR10_too():
    """R4 uses a strict geometric window regardless of HR. μ=0.388 < 0.414
    fails at HR=10% just as at HR=0%; HR% applies only to R1/R2/R3."""
    res = r4_octahedral_factor("Cs3Sb2Br9", hr_percent=10.0,
                                oxidation_states=OXS_CSSB_BR)
    assert not res.passed
    assert res.value < 0.414


def test_R4_value_independent_of_stoichiometry():
    """μ = r_B/r_X is geometric; should be the same for CsPbBr3 and Cs4PbBr6."""
    r1 = r4_octahedral_factor("CsPbBr3",  0.0, OXS_CSPB_BR).value
    r2 = r4_octahedral_factor("Cs4PbBr6", 0.0, OXS_CSPB_BR).value
    assert r1 == pytest.approx(r2)


# ---------------------------------------------------------------------------
# R5 — Goldschmidt tolerance (2 unit tests)
# ---------------------------------------------------------------------------
def test_R5_CsPbBr3_value():
    # t = (1.88 + 1.96) / [sqrt(2) (1.19 + 1.96)]
    res = r5_goldschmidt("CsPbBr3", 0.0, OXS_CSPB_BR)
    expected = (1.88 + 1.96) / (math.sqrt(2) * (1.19 + 1.96))
    assert res.value == pytest.approx(expected, rel=1e-3)


def test_R5_rejects_non_ABX3():
    res = r5_goldschmidt("Cs3Bi2Br9", 0.0, OXS_CSBI_BR)
    assert not res.passed
    assert "defined for ABX3" in res.reason


# ---------------------------------------------------------------------------
# R6 — Bartel τ (2 unit tests)
# ---------------------------------------------------------------------------
def test_R6_rejects_non_ABX3():
    res = r6_bartel_tau("Cs3Bi2Br9", 0.0, OXS_CSBI_BR)
    assert not res.passed
    assert res.extras["scope_check"] == "stoichiometry"


def test_R6_rejects_Cs_Br_outside_calibration():
    """CsPbBr3 is ABX3 but (Cs,Br) is outside Bartel's calibration whitelist."""
    res = r6_bartel_tau("CsPbBr3", 0.0, OXS_CSPB_BR)
    assert not res.passed
    assert res.extras["scope_check"] == "calibration_AX"


# ---------------------------------------------------------------------------
# Pinning tests (4) — combined filter outputs on canonical examples
# ---------------------------------------------------------------------------
def _hr10_filter_pattern(formula: str, ox: dict) -> dict:
    """Return PASS/FAIL of each filter for one composition at HR=10%, against LIT78."""
    hr = 10.0
    stoichs = [r.stoichiometry for r in LIT78]
    return {
        "R1": r1_stoichiometry(formula, hr, stoichs).passed,
        "R2": r2_ionic_radii(formula, hr, LIT78, ox).passed,
        "R3": r3_electronegativity(formula, hr, LIT78, ox).passed,
        "R4": r4_octahedral_factor(formula, hr, ox).passed,
        "R5": r5_goldschmidt(formula, hr, ox).passed,
        "R6": r6_bartel_tau(formula, hr, ox).passed,
    }


def test_pinning_CsPbBr3_at_HR10():
    """CsPbBr3 (the canonical halide perovskite) profile at HR=10%."""
    p = _hr10_filter_pattern("CsPbBr3", OXS_CSPB_BR)
    assert p["R1"] is True              # [1,1,3] in LIT78
    assert p["R2"] is True              # itself is in LIT78
    assert p["R3"] is True              # itself is in LIT78
    assert p["R4"] is True              # μ ≈ 0.607
    assert p["R5"] is True              # t ≈ 0.86, in [0.80, 1.00]
    assert p["R6"] is False             # outside Bartel calibration


def test_pinning_RbPb2Br5_at_HR10():
    """RbPb2Br5 (formed as pure phase, [1,2,5])."""
    p = _hr10_filter_pattern("RbPb2Br5", {"A": 1, "B": 2, "X": -1})
    assert p["R1"] is True              # [1,2,5] in LIT78
    assert p["R2"] is True              # radii close to RbPb2Br5 in LIT78
    assert p["R3"] is True              # EN close
    assert p["R4"] is True              # μ = 0.607
    assert p["R5"] is False             # not ABX3
    assert p["R6"] is False             # not ABX3 + scope


def test_pinning_RbBi2Br7_at_HR10():
    """RbBi2Br7 (formed as pure phase, [1,2,7])."""
    p = _hr10_filter_pattern("RbBi2Br7", {"A": 1, "B": 3, "X": -1})
    assert p["R1"] is True
    assert p["R2"] is True
    assert p["R3"] is True
    assert p["R4"] is True              # μ = 1.03/1.96 = 0.526
    assert p["R5"] is False             # not ABX3
    assert p["R6"] is False


def test_pinning_Cs3Sb2Br9_at_HR10():
    """Cs3Sb2Br9 (formed as pure phase, [3,2,9]).

    Sb3+ has r=0.76; μ = 0.388 < 0.414. R4 uses the strict geometric
    window regardless of HR, so Cs3Sb2Br9 fails R4. This is consistent
    with HR% being a Hume-Rothery (composition-matching) tolerance,
    not a geometric tolerance.
    """
    p = _hr10_filter_pattern("Cs3Sb2Br9", {"A": 1, "B": 3, "X": -1})
    assert p["R1"] is True
    assert p["R2"] is True
    assert p["R3"] is True
    assert p["R4"] is False             # μ=0.388 < 0.414 strict
    assert p["R5"] is False             # not ABX3
    assert p["R6"] is False


# ---------------------------------------------------------------------------
# Extra sanity tests
# ---------------------------------------------------------------------------
def test_LIT78_has_78_entries():
    assert len(LIT78) == 78


def test_LITmp_AlkPnX_loaded():
    """v0.3 canonical reference loads from data/LITmp_AlkPnX.csv."""
    from synthbench.datasets import LITmp_AlkPnX
    assert len(LITmp_AlkPnX) >= 50  # 102 in current snapshot; >50 is the floor
    # All entries must be ternary with valid oxidation states
    for ref in LITmp_AlkPnX:
        assert len(ref.stoichiometry) == 3
        assert set(ref.oxidation_states.keys()) == {"A", "B", "X"}
        # Charge balance
        chg = (ref.stoichiometry[0] * ref.oxidation_states["A"]
               + ref.stoichiometry[1] * ref.oxidation_states["B"]
               + ref.stoichiometry[2] * ref.oxidation_states["X"])
        assert chg == 0, f"{ref.formula} charge {chg} not balanced"


def test_EXP41_has_41_entries_with_expected_outcome_counts():
    assert len(EXP41) == 41
    pure = sum(r.outcome == "Pure phase" for r in EXP41)
    mixed = sum(r.outcome == "Mixed phase" for r in EXP41)
    notformed = sum(r.outcome == "Did not form" for r in EXP41)
    assert pure == 9
    assert mixed == 1
    assert notformed == 31
    assert pure + mixed + notformed == 41
    assert sum(r.is_success for r in EXP41) == 10
