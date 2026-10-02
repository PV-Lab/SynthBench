#!/usr/bin/env python3
"""Compare the 102-compound experimental reference with the new R1 pool.

The new class_stoich_reference.csv contains stoichiometry only, so it cannot
replace the full R2/R3 reference (those filters need reference formulas and
oxidation states). This script therefore changes only R1 and holds R2/R3/R4-R6
at the existing LITmp_AlkPnX definition.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from run_experimental import EXP41, FILTER_IDS, HR_GRID, evaluate_filters, confusion_metrics
from synthbench.datasets import LITmp_AlkPnX
from synthbench.filters.base import stoichiometry_vector


def load_class_stoich(path: Path, chemistry_class: str) -> set[tuple[int, int, int]]:
    keys = set()
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["chem_class"] == chemistry_class:
                keys.add(tuple(sorted(int(row[f"stoich_n{i}"]) for i in (1, 2, 3))))
    return keys


def rows_for_new_r1(reference_path: Path):
    new_keys = load_class_stoich(reference_path, "halide")
    old_reference = LITmp_AlkPnX
    rows = []
    for hr in HR_GRID:
        for row in EXP41:
            loo_reference = [r for r in old_reference if r.formula != row.composition]
            verdicts = evaluate_filters(row, hr, loo_reference)
            candidate_key = tuple(sorted(stoichiometry_vector(row.composition)))
            r1 = candidate_key in new_keys
            verdicts["R1"] = r1
            verdicts["R1R2"] = r1 and verdicts["R2"]
            verdicts["R1R3"] = r1 and verdicts["R3"]
            verdicts["R1R2R3"] = r1 and verdicts["R2"] and verdicts["R3"]
            verdicts["R1R2R3R4"] = verdicts["R1R2R3"] and verdicts["R4"]
            verdicts["R1R2R3R5"] = verdicts["R1R2R3"] and verdicts["R5"]
            verdicts["R1R2R3R6"] = verdicts["R1R2R3"] and verdicts["R6"]
            verdicts["ALL"] = verdicts["R1R2R3"] and verdicts["R4"] and verdicts["R5"] and verdicts["R6"]
            rows.append({
                "fig": row.fig,
                "composition": row.composition,
                "stoichiometry": str(row.stoichiometry),
                "outcome": row.outcome,
                "is_success": int(row.is_success),
                "hr_percent": hr,
                **{f"pass_{key}": int(value) for key, value in verdicts.items()},
            })
    return rows, len(new_keys)


def write_csv(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def print_summary(rows):
    rows = [row for row in rows if row["hr_percent"] == 10.0]
    successes = [row["is_success"] == 1 for row in rows]
    print("\n=== Summary @ HR=10% — new class-specific R1 ===")
    for key in FILTER_IDS:
        passes = [row[f"pass_{key}"] == 1 for row in rows]
        precision, recall, f1 = confusion_metrics(passes, successes)
        print(f"  {key:<10s} P={precision:.3f}  R={recall:.3f}  F1={f1:.3f}  "
              f"PASS={sum(passes)}/{len(rows)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=PROJECT_ROOT / "data" / "class_stoich_reference.csv")
    parser.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "output_data" / "exp41_class_stoich")
    args = parser.parse_args()
    rows, n_keys = rows_for_new_r1(args.reference)
    write_csv(args.out_dir / "exp41_class_stoich_LOO_all_HR.csv", rows)
    write_csv(args.out_dir / "exp41_class_stoich_LOO_HR10pct.csv",
              [row for row in rows if row["hr_percent"] == 10.0])
    print(f"Loaded {n_keys} halide stoichiometries from {args.reference}")
    print(f"Wrote {len(rows)} rows to {args.out_dir}")
    print_summary(rows)


if __name__ == "__main__":
    main()
