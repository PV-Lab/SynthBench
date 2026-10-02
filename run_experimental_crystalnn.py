#!/usr/bin/env python3
"""Compare experimental R2 using CrystalNN-transferred coordination numbers.

R1, R3, and the geometric filters remain the existing experimental definitions.
For R2, each candidate inherits the modal A/B/X CN tuple from compatible
ICSD-positive MP references in coordination_platform_102.csv.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from run_experimental import EXP41, HR_GRID, FILTER_IDS, confusion_metrics, evaluate_filters
from synthbench.datasets import LITmp_AlkPnX, candidate_oxidation_states
from synthbench.filters.base import assign_sites, stoichiometry_vector
from synthbench.filters.data_tables import shannon_radius
from synthbench.filters.r2_ionic_radii import ReferenceCompound, _reference_radii_by_stoich


def load_rows(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def reference_cn_map(platform_rows):
    return {
        row["formula"]: {
            site: int(float(row[f"crystalnn_cn_{site}"]))
            for site in ("A", "B", "X")
        }
        for row in platform_rows
        if row["crystalnn_status"] == "ok"
    }


def enrich_references(references, cn_by_formula):
    enriched = []
    for ref in references:
        enriched.append(ReferenceCompound(
            formula=ref.formula,
            stoichiometry=ref.stoichiometry,
            oxidation_states=ref.oxidation_states,
            coordination_numbers=cn_by_formula.get(ref.formula),
        ))
    return enriched


def transferred_cn(candidate, oxidation_states, references, cn_by_formula):
    sites = assign_sites(candidate.composition)
    target_stoich = stoichiometry_vector(candidate.composition)
    target_x = sites["X"][0]
    target_b_charge = oxidation_states["B"]
    matches = []
    for ref in references:
        if list(ref.stoichiometry) != list(target_stoich):
            continue
        try:
            ref_sites = assign_sites(ref.formula)
        except ValueError:
            continue
        if ref_sites["X"][0] != target_x:
            continue
        if ref.oxidation_states.get("B") != target_b_charge:
            continue
        if ref.formula in cn_by_formula:
            matches.append(cn_by_formula[ref.formula])
    if not matches:
        return None
    return {
        site: Counter(item[site] for item in matches).most_common(1)[0][0]
        for site in ("A", "B", "X")
    }


def candidate_r2(candidate, ox, references, cn_by_formula, hr):
    cn = transferred_cn(candidate, ox, references, cn_by_formula)
    if cn is None:
        return False, "no compatible CrystalNN CN reference", None
    sites = assign_sites(candidate.composition)
    radii = {}
    try:
        for site in ("A", "B", "X"):
            radii[site] = shannon_radius(sites[site][0], ox[site], cn[site])
    except KeyError as exc:
        return False, f"missing candidate Shannon radius: {exc}", cn
    ref_radii = _reference_radii_by_stoich(
        references, stoichiometry_vector(candidate.composition),
        sites["X"][0], ox["B"],
    )
    passes = {}
    for site in ("A", "B", "X"):
        if not ref_radii[site]:
            passes[site] = False
        else:
            passes[site] = min(
                abs(radii[site] - value) / abs(value) * 100.0
                for value in ref_radii[site] if value != 0
            ) <= hr
    return all(passes.values()), f"CN={cn}; sites={passes}", cn


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", type=Path, default=here / "data" / "coordination_platform_102.csv")
    parser.add_argument("--out-dir", type=Path, default=here / "output_data" / "exp41_crystalnn")
    args = parser.parse_args()

    platform = load_rows(args.platform)
    cn_by_formula = reference_cn_map(platform)
    references = enrich_references(LITmp_AlkPnX, cn_by_formula)
    rows = []
    for hr in HR_GRID:
        for candidate in EXP41:
            ox = candidate_oxidation_states(candidate)
            loo = [ref for ref in references if ref.formula != candidate.composition]
            cn = transferred_cn(candidate, ox, loo, cn_by_formula)
            new = evaluate_filters(candidate, hr, loo, cn)
            reason = "CrystalNN CN transferred" if cn else "no compatible CrystalNN CN reference; fixed defaults used"
            rows.append({
                "fig": candidate.fig, "composition": candidate.composition,
                "outcome": candidate.outcome, "is_success": int(candidate.is_success),
                "hr_percent": hr, "transferred_cn": str(cn or ""),
                "r2_reason": reason,
                **{f"pass_{key}": int(value) for key, value in new.items()},
            })
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out = args.out_dir / "exp41_crystalnn_LOO_all_HR.csv"
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    hr10 = [row for row in rows if row["hr_percent"] == 10.0]
    successes = [row["is_success"] == 1 for row in hr10]
    print(f"Wrote {out} ({len(rows)} rows)")
    print("=== CrystalNN-transferred R2 @ HR=10% ===")
    for key in FILTER_IDS:
        passed = [row[f"pass_{key}"] == 1 for row in hr10]
        p, r, f1 = confusion_metrics(passed, successes)
        print(f"{key:<10} P={p:.3f} R={r:.3f} F1={f1:.3f} PASS={sum(passed)}/41")


if __name__ == "__main__":
    main()
