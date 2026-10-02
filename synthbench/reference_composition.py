"""Pymatgen-backed formula normalization for the reference database."""
from __future__ import annotations

from dataclasses import dataclass

from pymatgen.core import Composition

HALIDES = {"F", "Cl", "Br", "I"}
CHALC = {"S", "Se", "Te"}


@dataclass(frozen=True)
class ReferenceComposition:
    """Canonical formula-order A/B/C representation of one ternary formula."""

    formula: str
    reduced_formula: str
    elements: tuple[str, str, str]
    amounts: tuple[int, int, int]
    chem_class: str

    @property
    def stoich_key(self) -> str:
        return "-".join(str(amount) for amount in self.amounts)


def chemistry_class(elements: tuple[str, str, str]) -> str:
    """Classify chemistry from the complete element set, not A/B/C labels."""
    element_set = set(elements)
    if "O" in element_set:
        return "oxide"
    if element_set & HALIDES:
        return "halide"
    if element_set & CHALC:
        return "chalcogenide"
    if "N" in element_set:
        return "nitride"
    if "C" in element_set:
        return "carbide"
    if "H" in element_set:
        return "hydride"
    return "intermetallic_or_other"


def normalize_ternary(formula: str) -> ReferenceComposition:
    """Parse and reduce a ternary formula using pymatgen only.

    A/B/C preserve the component order in the formula parsed by pymatgen;
    they do not imply crystallographic sites or oxidation-state roles.
    """
    if not isinstance(formula, str) or not formula.strip():
        raise ValueError("formula must be a non-empty string")
    composition = Composition(formula.strip()).reduced_composition
    amounts = composition.get_el_amt_dict()
    if len(amounts) != 3:
        raise ValueError(f"{formula!r} is not ternary: {len(amounts)} elements")
    elements = tuple(amounts)
    integer_amounts = tuple(int(round(amounts[element])) for element in elements)
    if any(abs(amounts[element] - round(amounts[element])) > 1e-8 for element in elements):
        raise ValueError(f"{formula!r} has non-integer reduced stoichiometry")
    return ReferenceComposition(
        formula=formula.strip(),
        reduced_formula=composition.reduced_formula,
        elements=elements,
        amounts=integer_amounts,
        chem_class=chemistry_class(elements),
    )
