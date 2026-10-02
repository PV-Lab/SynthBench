#!/usr/bin/env python3
"""Build a coordination reference for the 102 MP-derived compounds."""
from __future__ import annotations

import argparse
import csv
from collections import Counter
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def representative_cn(values):
    if not values:
        return None
    return Counter(values).most_common(1)[0][0]


def site_indices(structure, symbol):
    return [i for i, site in enumerate(structure) if site.specie.symbol == symbol]


def calculate_site_cn(structure, reference, cnn):
    sites = {
        "A": (reference["A_site"], int(reference["stoich_A"])),
        "B": (reference["B_site"], int(reference["stoich_B"])),
        "X": (reference["X_site"], int(reference["stoich_X"])),
    }
    result = {}
    for site_name in ("A", "B", "X"):
        symbol, _ = sites[site_name]
        indices = site_indices(structure, symbol)
        if not indices:
            raise ValueError(f"no structure sites found for {site_name}={symbol}")
        raw_values = [cnn.get_cn(structure, i) for i in indices]
        if any(value is None or value <= 0 for value in raw_values):
            raise ValueError(f"unresolved CN for {site_name}={symbol}: {raw_values}")
        values = [int(round(value)) for value in raw_values]
        result[f"cn_{site_name}"] = representative_cn(values)
        result[f"cn_{site_name}_all"] = ";".join(str(v) for v in values)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path,
                        default=PROJECT_ROOT / "data" / "LITmp_AlkPnX.csv")
    parser.add_argument("--out", type=Path,
                        default=PROJECT_ROOT / "data" / "coordination_reference_102.csv")
    parser.add_argument("--limit", type=int, default=None,
                        help="process only the first N references for a smoke test")
    parser.add_argument("--weighted", action="store_true",
                        help="use CrystalNN weighted coordination before rounding")
    parser.add_argument("--method", choices=["crystalnn", "voronoi", "econ"],
                        default="crystalnn",
                        help="coordination method: CrystalNN, VoronoiNN, or EconNN")
    args = parser.parse_args()

    try:
        from mp_api.client import MPRester
        from pymatgen.analysis.local_env import CrystalNN, EconNN, VoronoiNN
    except ImportError as exc:
        raise SystemExit("Install mp-api and pymatgen in the active environment") from exc

    rows = []
    with args.reference.open(encoding="utf-8") as handle:
        data_lines = [line for line in handle
                  if line.strip() and not line.lstrip().startswith(("#", '"#'))]
        references = list(csv.DictReader(data_lines, skipinitialspace=True))
    if args.limit is not None:
        references = references[:args.limit]

    if args.method == "crystalnn":
        cnn = CrystalNN(weighted_cn=args.weighted)
        method_label = "CrystalNN_weighted" if args.weighted else "CrystalNN"
    elif args.method == "voronoi":
        cnn = VoronoiNN()
        method_label = "VoronoiNN"
    else:
        cnn = EconNN()
        method_label = "EconNN"
    with MPRester() as mpr:
        for number, reference in enumerate(references, 1):
            formula = reference["formula"]
            mp_id = reference["mp_ids"].split(";")[0]
            row = {
                "formula": formula,
                "mp_id": mp_id,
                "A_site": reference["A_site"],
                "B_site": reference["B_site"],
                "X_site": reference["X_site"],
                "stoich_A": reference["stoich_A"],
                "stoich_B": reference["stoich_B"],
                "stoich_X": reference["stoich_X"],
                "ox_A": reference["ox_A"],
                "ox_B": reference["ox_B"],
                "ox_X": reference["ox_X"],
                "status": "ok",
                "error": "",
                "cn_method": method_label,
            }
            try:
                structure = mpr.get_structure_by_material_id(mp_id)
                row.update(calculate_site_cn(structure, reference, cnn))
            except Exception as exc:
                row["status"] = "failed"
                row["error"] = f"{type(exc).__name__}: {exc}"
                for site_name in ("A", "B", "X"):
                    row[f"cn_{site_name}"] = ""
                    row[f"cn_{site_name}_all"] = ""
            rows.append(row)
            print(f"[{number}/{len(references)}] {formula} {mp_id}: {row['status']}", flush=True)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    ok = sum(row["status"] == "ok" for row in rows)
    print(f"Wrote {args.out}: {ok}/{len(rows)} structures processed successfully")


if __name__ == "__main__":
    main()
