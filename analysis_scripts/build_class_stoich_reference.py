#!/usr/bin/env python3
"""Build class-specific ternary stoichiometry references from an MP parquet.

The output contains one row per unique reduced stoichiometry and chemistry class
among ICSD-positive ternaries. It is intentionally separate from run_mp_scale.py
so the reference can be inspected or regenerated without changing evaluation.

Example:
    python analysis_scripts/build_class_stoich_reference.py \
        --parquet data/mp_with_icsd_labels_20260110_cleaned.parquet \
        --out data/class_stoich_reference.csv
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from synthbench.reference_composition import normalize_ternary


def _is_positive(value) -> bool:
    """Accept bool, numeric, and common string representations from parquet."""
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "t", "yes", "y"}
    return bool(value)


def build_reference(parquet_path: Path, max_rows: int | None = None):
    try:
        import pandas as pd
        from pymatgen.core import Composition
    except ImportError as exc:
        raise SystemExit(
            "This script requires pandas, pyarrow, and pymatgen: "
            "pip install pandas pyarrow pymatgen"
        ) from exc

    df = pd.read_parquet(parquet_path)
    required = {"nelements", "icsd_positive_any"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"Missing required parquet columns: {sorted(missing)}")
    formula_col = "formula_pretty" if "formula_pretty" in df.columns else "composition"
    if formula_col not in df.columns:
        raise SystemExit("Parquet needs formula_pretty or composition")

    df = df[df["nelements"].astype(int) == 3]
    df = df[df["icsd_positive_any"].map(_is_positive)]
    if max_rows is not None:
        df = df.head(max_rows)

    # Keyed by class and a canonical, element-independent A/B/C tuple.
    groups = defaultdict(lambda: {"formulas": set(), "n_rows": 0})
    skipped = 0
    for raw_formula in df[formula_col]:
        try:
            normalized = normalize_ternary(str(raw_formula))
            counts = normalized.amounts
            cls = normalized.chem_class
            key = (cls, counts)
            groups[key]["formulas"].add(normalized.reduced_formula)
            groups[key]["n_rows"] += 1
        except Exception:
            skipped += 1

    rows = []
    for (cls, counts), data in sorted(groups.items()):
        rows.append({
            "chem_class": cls,
            "stoich_key": "-".join(str(n) for n in counts),
            "stoich_A": counts[0],
            "stoich_B": counts[1],
            "stoich_C": counts[2],
            "n_icsd_mp_rows": data["n_rows"],
            "n_unique_formulas": len(data["formulas"]),
            "representative_formulas": ";".join(sorted(data["formulas"])),
        })
    return rows, len(df), skipped


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--parquet",
        type=Path,
        default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet",
        help="MP parquet containing formula and icsd_positive_any columns",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=PROJECT_ROOT / "data" / "class_stoich_reference.csv",
        help="Output CSV path",
    )
    parser.add_argument("--max-rows", type=int, default=None)
    args = parser.parse_args()

    rows, n_candidates, n_skipped = build_reference(args.parquet, args.max_rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else [
            "chem_class", "stoich_key", "stoich_A", "stoich_B", "stoich_C",
            "n_icsd_mp_rows", "n_unique_formulas", "representative_formulas",
        ])
        writer.writeheader()
        writer.writerows(rows)

    by_class = defaultdict(int)
    for row in rows:
        by_class[row["chem_class"]] += 1
    print(f"ICSD-positive ternary rows considered: {n_candidates}")
    print(f"Rows skipped during formula reduction: {n_skipped}")
    print(f"Unique class-specific stoichiometries: {len(rows)}")
    print("Counts by class:", dict(sorted(by_class.items())))
    print(f"Wrote: {args.out}")


if __name__ == "__main__":
    main()
