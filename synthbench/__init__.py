"""synthbench v0.2.1 — algorithmic filters for synthesizability screening.

Six filters mimicking expert reasoning from the heuristics interviews:

  R1  Stoichiometry           — composition appears in a reference space
  R2  Ionic radii (Hume-Rothery) — site radii within HR% of reference compounds
  R3  Electronegativity        — Pauling EN differences within HR% of reference
  R4  Octahedral factor        — μ = r_B / r_X within [0.414, 0.732]
  R5  Goldschmidt tolerance    — t = (r_A + r_X) / (sqrt(2) (r_B + r_X)) within [0.80, 1.00]
  R6  Bartel τ                 — Bartel et al. 2019 generalized tolerance factor

Each filter exposes a ``screen(composition, hr_percent, reference)`` function that
returns a ``FilterResult`` carrying ``passed: bool``, the computed value(s), and
a human-readable ``reason`` string.
"""

__version__ = "0.4.3"

from synthbench.filters.r1_stoichiometry import r1_stoichiometry
from synthbench.filters.r2_ionic_radii import r2_ionic_radii
from synthbench.filters.r3_electronegativity import r3_electronegativity
from synthbench.filters.r4_octahedral_factor import r4_octahedral_factor
from synthbench.filters.r5_goldschmidt import r5_goldschmidt
from synthbench.filters.r6_bartel_tau import r6_bartel_tau
from synthbench.filters.base import FilterResult

ALL_FILTERS = {
    "R1": r1_stoichiometry,
    "R2": r2_ionic_radii,
    "R3": r3_electronegativity,
    "R4": r4_octahedral_factor,
    "R5": r5_goldschmidt,
    "R6": r6_bartel_tau,
}

__all__ = [
    "r1_stoichiometry", "r2_ionic_radii", "r3_electronegativity",
    "r4_octahedral_factor", "r5_goldschmidt", "r6_bartel_tau",
    "FilterResult", "ALL_FILTERS", "__version__",
]
