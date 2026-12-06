"""Curated Shannon ionic radii (Å) and Pauling electronegativities.

Coverage: the alkali / alkaline-earth / heavy-pnictogen-and-Pb / halide systems
needed for the perovskite-inspired retrospective. Each entry is keyed by
``(element, oxidation_state, coordination_number)`` per Shannon (1976).

If the user requests an unknown (elem, OS, CN) tuple, the helper falls back to
the most commonly tabulated CN (12 for A-site cations, 6 for B-site cations
and X-site anions). Extend ``SHANNON`` to broaden coverage.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# The single source of truth for ionic radii. Every row carries its source URL and
# a citation: Shannon (1976) via the Imperial College database for most ions,
# Shannon-compatible literature values for ions Shannon does not list (Sn2+).
# analysis_scripts/compare_shannon_table.py audits the Shannon rows against a fresh
# download but never writes to this file.
_RADII_CSV = Path(__file__).resolve().parents[2] / "data" / "ionic_radii.csv"


def _load_shannon_radii() -> Dict[Tuple[str, int, int], float]:
    radii: Dict[Tuple[str, int, int], float] = {}
    if not _RADII_CSV.exists():
        return radii
    with _RADII_CSV.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    rows.sort(key=lambda row: (row["element"], int(row["charge"]),
                               int(row["coordination_number"]),
                               row.get("spin_state") != "High Spin"))
    for row in rows:
        key = (row["element"], int(row["charge"]),
               int(row["coordination_number"]))
        if key not in radii:
            radii[key] = float(row["ionic_radius_A"])
    return radii


SHANNON = _load_shannon_radii()


def shannon_radii_for_ion(element: str, charge: int) -> List[Tuple[int, float]]:
    """Return all tabulated ``(CN, radius_A)`` entries for an ion."""
    return sorted(
        (coordination_number, radius)
        for (candidate_element, candidate_charge, coordination_number), radius
        in SHANNON.items()
        if candidate_element == element and candidate_charge == charge
    )


def mean_shannon_radius_for_ion(element: str, charge: int) -> Optional[float]:
    """Return the unweighted mean radius across an ion's tabulated CNs."""
    entries = shannon_radii_for_ion(element, charge)
    if not entries:
        return None
    return sum(radius for _, radius in entries) / len(entries)


def shannon_radius_entry(
    element: str,
    charge: int,
    coord_number: int,
) -> Tuple[int, float]:
    """Return the exact or nearest-CN ``(CN, radius_A)`` table entry."""
    entries = shannon_radii_for_ion(element, charge)
    if not entries:
        raise KeyError(
            f"No Shannon radius for ({element!r}, charge={charge}, CN={coord_number})"
        )
    return min(entries, key=lambda item: (abs(item[0] - coord_number), item[0]))


# Pauling electronegativity (no unit)
PAULING_EN: Dict[str, float] = {
    "Li": 0.98, "Na": 0.93, "K": 0.82, "Rb": 0.82, "Cs": 0.79,
    "Be": 1.57, "Mg": 1.31, "Ca": 1.00, "Sr": 0.95, "Ba": 0.89,
    "Pb": 2.33, "Sn": 1.96, "Bi": 2.02, "Sb": 2.05, "In": 1.78,
    "Ti": 1.54, "Zr": 1.33, "Hf": 1.30,
    "Mn": 1.55, "Fe": 1.83, "Co": 1.88, "Ni": 1.91, "Cu": 1.90,
    "Zn": 1.65, "Ag": 1.93, "Au": 2.54, "Cd": 1.69, "Hg": 2.00, "Tl": 1.62,
    "Mo": 2.16, "W": 2.36, "V": 1.63, "Cr": 1.66, "Nb": 1.60, "Ta": 1.50,
    "Re": 1.90, "Ru": 2.20, "Os": 2.20, "Rh": 2.28, "Ir": 2.20,
    "Pd": 2.20, "Pt": 2.28,
    "Al": 1.61, "Ga": 1.81, "Si": 1.90, "Ge": 2.01, "P": 2.19, "As": 2.18,
    "F":  3.98, "Cl": 3.16, "Br": 2.96, "I":  2.66,
    "O":  3.44, "S":  2.58, "Se": 2.55, "Te": 2.10,
    "N":  3.04, "C":  2.55, "H":  2.20,
    # Rare earths (all ~1.10-1.27)
    "Y": 1.22, "La": 1.10, "Ce": 1.12, "Pr": 1.13, "Nd": 1.14, "Sm": 1.17,
    "Eu": 1.20, "Gd": 1.20, "Tb": 1.20, "Dy": 1.22, "Ho": 1.23, "Er": 1.24,
    "Tm": 1.25, "Yb": 1.10, "Lu": 1.27, "Sc": 1.36,
    # Actinides
    "Ac": 1.10, "Th": 1.30, "U": 1.38,
}


def shannon_radius(
    element: str,
    charge: int,
    coord_number: Optional[int] = None,
) -> float:
    """Return the Shannon ionic radius (Å) for ``(element, charge, CN)``.

    If the requested CN is missing, use the available CN closest to it. Ties
    are resolved in favor of the lower CN. If ``coord_number`` is ``None``,
    use the canonical fallback CN: 12 for selected +1/+2 cations and 6
    otherwise.
    """
    if coord_number is not None:
        return shannon_radius_entry(element, charge, coord_number)[1]

    candidates = shannon_radii_for_ion(element, charge)
    if candidates:
        fallback_cn = 12 if (charge in (1, 2) and element in
                             {"Li", "Na", "K", "Rb", "Cs",
                              "Sr", "Ba", "Ca"}) else 6
        fallback_key = (element, charge, fallback_cn)
        if fallback_key in SHANNON:
            return SHANNON[fallback_key]
        return sum(radius for _, radius in candidates) / len(candidates)

    raise KeyError(
        f"No Shannon radius for ({element!r}, charge={charge}, CN={coord_number})"
    )


def pauling_en(element: str) -> float:
    """Pauling electronegativity for ``element`` (KeyError if not tabulated)."""
    if element not in PAULING_EN:
        raise KeyError(f"No Pauling EN for {element!r}")
    return PAULING_EN[element]
