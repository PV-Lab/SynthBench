"""Six algorithmic filters."""

from synthbench.filters.r1_stoichiometry import r1_stoichiometry
from synthbench.filters.r2_ionic_radii import r2_ionic_radii, ReferenceCompound
from synthbench.filters.r3_electronegativity import r3_electronegativity
from synthbench.filters.r4_octahedral_factor import r4_octahedral_factor
from synthbench.filters.r5_goldschmidt import r5_goldschmidt
from synthbench.filters.r6_bartel_tau import r6_bartel_tau, CALIBRATED_AX, TAU_THRESHOLD
from synthbench.filters.base import FilterResult

__all__ = [
    "r1_stoichiometry", "r2_ionic_radii", "r3_electronegativity",
    "r4_octahedral_factor", "r5_goldschmidt", "r6_bartel_tau",
    "FilterResult", "ReferenceCompound", "CALIBRATED_AX", "TAU_THRESHOLD",
]
