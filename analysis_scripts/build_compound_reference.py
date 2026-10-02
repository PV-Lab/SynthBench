#!/usr/bin/env python3
"""Build one generic A/B/C reference record per ICSD-positive MP ternary.

A, B, and C are generic component labels ordered alphabetically by element
symbol. They do not imply cation/anion roles. ABX-specific site roles can be
added later by the filter adapter.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import pandas as pd

from synthbench.reference_composition import normalize_ternary


def as_list(value):
    if isinstance(value, str):
        return [value]
    if value is None:
        return []
    return [str(item) for item in value]


def build_record(row):
    formula = str(row["formula_pretty"])
    normalized = normalize_ternary(formula)
    elements = normalized.elements
    counts = normalized.amounts
    material_ids = as_list(row.get("material_ids"))
    icsd_ids = as_list(row.get("icsd_ids_all"))
    record = {
        "formula": formula,
        "reduced_formula": normalized.reduced_formula,
        "material_ids": material_ids,
        "icsd_ids": icsd_ids,
        "chem_class": normalized.chem_class,
        "element_A": elements[0],
        "element_B": elements[1],
        "element_C": elements[2],
        "stoich_A": counts[0],
        "stoich_B": counts[1],
        "stoich_C": counts[2],
        "stoich_key": normalized.stoich_key,
        "energy_above_hull_min_eV": float(row["energy_above_hull_min"]),
        "n_polymorphs": int(row["n_polymorphs"]),
        "icsd_positive": True,
    }
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "data" / "icsd_compound_reference_ABC.csv")
    parser.add_argument("--json-dir", type=Path, default=PROJECT_ROOT / "data" / "icsd_compound_reference_json")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()

    df = pd.read_parquet(args.parquet)
    df = df[(df["nelements"].astype(int) == 3) & df["icsd_positive_any"].astype(bool)]
    if args.limit is not None:
        df = df.head(args.limit)

    records = []
    skipped = 0
    for _, row in df.iterrows():
        try:
            records.append(build_record(row))
        except (KeyError, ValueError, TypeError):
            skipped += 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = list(records[0]) if records else []
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            writer.writerow({field: ";".join(record[field]) if isinstance(record[field], list) else record[field]
                             for field in fields})

    args.json_dir.mkdir(parents=True, exist_ok=True)
    for record in records:
        mp_id = record["material_ids"][0] if record["material_ids"] else record["reduced_formula"]
        (args.json_dir / f"{mp_id}.json").write_text(
            json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    print(f"ICSD-positive ternary rows considered: {len(df)}")
    print(f"Compound records written: {len(records)}")
    print(f"Rows skipped: {skipped}")
    print(f"Wrote CSV: {args.out}")
    print(f"Wrote JSON directory: {args.json_dir}")


if __name__ == "__main__":
    main()
