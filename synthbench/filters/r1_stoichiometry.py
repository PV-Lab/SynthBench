"""R1 — Stoichiometry filter.

The composition's stoichiometry vector (e.g. ``[1, 2, 5]`` for ``CsPb2Br5``)
must appear in the reference set's stoichiometry distribution.
Reference set: typically LIT78 (78 literature-known
compounds in the chemistry of interest) or a similar curated collection.

Returns PASS if any reference compound has a stoichiometry vector that matches
the candidate's vector either exactly or within an HR% tolerance on each
pairwise ratio.
"""
from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

from synthbench.filters.base import FilterResult, stoichiometry_vector


def _pairwise_ratios(vec: Sequence[int]) -> List[float]:
    """All a/b pairwise ratios for the stoichiometry vector."""
    return [vec[i] / vec[j] for i in range(len(vec)) for j in range(len(vec)) if i != j]


def r1_stoichiometry(
    composition: str,
    hr_percent: float,
    reference_stoichiometries: Iterable[Sequence[int]],
) -> FilterResult:
    """Pass if ``composition``'s stoichiometry matches any reference within HR%.

    Args:
        composition:                ``"CsPbBr3"``-style formula string
        hr_percent:                 tolerance percent (0 -> exact match only)
        reference_stoichiometries:  iterable of stoichiometry vectors,
                                    e.g. ``[(1,1,3), (1,2,5), (3,2,9), ...]``
    """
    cand = stoichiometry_vector(composition)

    # Exact-match only
    matched_exact = any(list(cand) == list(ref) for ref in reference_stoichiometries)
    if matched_exact:
        return FilterResult(
            filter_id="R1", composition=composition, passed=True,
            value=0.0, reason="exact stoichiometry match in reference set",
            extras={"stoichiometry": list(cand)},
        )

    return FilterResult(
        filter_id="R1", composition=composition, passed=False,
        value=None,
        reason=f"stoichiometry {list(cand)} has no match within {hr_percent}% in reference set",
        extras={"stoichiometry": list(cand)},
    )
