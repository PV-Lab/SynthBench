#!/usr/bin/env python3
"""Scope table: where every MP ternary ends up, and which filters it gets.

Reads the outputs of build_extended_ternary_list.py (accepted list and rejection
audit) and accounts for every unique ternary formula in the parquet exactly
once. Fails if the counts do not add up.

Writes output_data/scope/scope_table.md and scope_table.csv.

Usage:
    python analysis_scripts/build_scope_table.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]

EVALUATED = [
    ("clean", "Single anion, A-site-list cation (main text)",
     "R1, R2, R3", "ABX; anion from F Cl Br I O S Se Te N"),
    ("A", "Single anion, cations outside the A-site list",
     "R1, R2, R3", "ABX; larger cation is A; e.g. ZnSnO3, AcIO4"),
    ("B", "Two anions, both with Shannon radii",
     "R1, R2, R3", "M, X1, X2; e.g. BiOCl, BiSI, TaON"),
    ("C", "Anion without a Shannon radius",
     "R1, R3", "P As Sb Bi C Si Ge H B anions; R2 not evaluated"),
]
REASONS = {
    "no_oxidation_guess": ("No oxidation-state guess", "Mostly intermetallics; pymatgen returns no guess"),
    "mixed_or_fractional_charge": ("Mixed or fractional charges", "e.g. Fe3O4, polysulfides"),
    "ambiguous_cation_charges": ("Ambiguous cation charges", "Another guess also passes with different charges"),
    "too_large_for_guess": ("Reduced formula over 40 atoms", "Oxidation-state guessing not attempted"),
    "missing_radius_or_en": ("Missing Shannon radius or Pauling EN", "For a cation charge or element (incl. borides: no EN for B)"),
    "anion_not_in_position_C": ("Anion not in formula position C", "Oxidation states and formula order disagree"),
    "nonstandard_anion_charge": ("Non-standard anion charge", "e.g. peroxide, azide, polyanion guesses"),
    "anion_not_most_electronegative": ("Anion not most electronegative", "Clean-list check"),
    "not_single_anion": ("Unsupported anion set", "Three anions, zero-charge element, or anion outside the lists"),
    "unsupported_anion": ("Unsupported anion set", "Three anions or an anion outside the lists"),
    "zero_charge_element": ("Unsupported anion set", "An element with charge 0"),
    "uncommon_cation_charge": ("Uncommon cation charge", "Not an ICSD-observed state"),
    "site_assignment_unsupported": ("Site assignment unsupported", "Not resolved by the extended rules"),
    "not_ternary": ("Not a clean ternary", "Unparseable or non-integer reduced formula"),
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parquet", type=Path,
                    default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    ap.add_argument("--accepted", type=Path, default=PROJECT_ROOT / "data" / "extended_ternaries.csv")
    ap.add_argument("--rejected", type=Path,
                    default=PROJECT_ROOT / "output_data" / "extended_audit" / "rejected.csv")
    ap.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "output_data" / "scope")
    a = ap.parse_args()

    universe = pd.read_parquet(a.parquet, columns=["formula_pretty", "nelements", "icsd_positive_any"])
    universe = universe[universe["nelements"].astype(int) == 3].drop_duplicates("formula_pretty")
    n_all, pos_all = len(universe), int(universe["icsd_positive_any"].sum())
    acc = pd.read_csv(a.accepted)
    rej = pd.read_csv(a.rejected)

    rows = []
    for group, label, filters, note in EVALUATED:
        g = acc[acc["group"] == group]
        rows.append(dict(section="Evaluated", category=f"{group}: {label}", formulas=len(g),
                         icsd_positive=int(g["icsd_positive"].sum()), filters=filters, notes=note))
    rej["label"] = rej["reason"].map(lambda r: REASONS.get(r, (r, ""))[0])
    for label, g in rej.groupby("label"):
        notes = "; ".join(sorted({REASONS.get(r, ("", ""))[1] for r in g["reason"]} - {""}))
        rows.append(dict(section="Excluded", category=label, formulas=len(g),
                         icsd_positive=int(g["icsd_positive"].sum()), filters="none", notes=notes))
    table = pd.DataFrame(rows)
    table["share_of_ternaries"] = table["formulas"] / n_all
    ev = table[table.section == "Evaluated"]
    ex = table[table.section == "Excluded"].sort_values("formulas", ascending=False)
    table = pd.concat([ev, ex])

    total = int(table["formulas"].sum())
    if total != n_all or int(table["icsd_positive"].sum()) != pos_all:
        raise SystemExit(f"Scope table does not add up: {total} formulas vs {n_all} ternaries")

    a.out_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(a.out_dir / "scope_table.csv", index=False, float_format="%.4f")

    def md_rows(df):
        return [f"| {r.category} | {r.formulas:,} | {r.icsd_positive:,} | "
                f"{100 * r.share_of_ternaries:.1f}% | {r.filters} | {r.notes} |"
                for r in df.itertuples()]
    head = ["| Category | Formulas | ICSD+ | Share | Filters | Notes |",
            "|---|---:|---:|---:|---|---|"]
    n_ev, p_ev = int(ev["formulas"].sum()), int(ev["icsd_positive"].sum())
    lines = [
        "# Scope of the SynthBench filters on Materials Project ternaries", "",
        f"Universe: {n_all:,} unique ternary formulas ({pos_all:,} ICSD-positive) in `{a.parquet.name}`.",
        f"Evaluated: {n_all and n_ev:,} ({100 * n_ev / n_all:.1f}%), {p_ev:,} ICSD-positive. "
        f"Excluded: {n_all - n_ev:,}.", "",
        "## Evaluated", "", *head, *md_rows(ev),
        f"| **Total evaluated** | **{n_ev:,}** | **{p_ev:,}** | **{100 * n_ev / n_all:.1f}%** | | |", "",
        "## Excluded", "", *head, *md_rows(ex),
        f"| **Total excluded** | **{n_all - n_ev:,}** | **{pos_all - p_ev:,}** | "
        f"**{100 * (n_all - n_ev) / n_all:.1f}%** | | |", "",
        "All filters use leave-one-out. R4-R6 are evaluated only in the experimental retrospective.",
        "",
    ]
    (a.out_dir / "scope_table.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"Wrote {a.out_dir / 'scope_table.md'}\nWrote {a.out_dir / 'scope_table.csv'}")


if __name__ == "__main__":
    main()
