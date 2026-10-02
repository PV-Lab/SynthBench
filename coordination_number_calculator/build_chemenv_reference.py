#!/usr/bin/env python3
"""Build a ChemEnv coordination reference for the 102 MP-derived compounds."""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def best_environment(environments):
    if not environments:
        raise ValueError("ChemEnv found no environment")
    valid = [env for env in environments if env.get("ce_symbol")]
    if not valid:
        raise ValueError("ChemEnv found no named environment")
    best = max(valid, key=lambda env: float(env.get("ce_fraction", 0.0)))
    match = re.search(r":(\d+)$", best["ce_symbol"])
    if not match:
        raise ValueError(f"cannot parse CN from {best['ce_symbol']}")
    return {
        "ce_symbol": best["ce_symbol"],
        "cn": int(match.group(1)),
        "fraction": float(best.get("ce_fraction", 1.0)),
        "csm": float(best.get("csm")) if best.get("csm") is not None else "",
        "all": json.dumps(environments, separators=(",", ":")),
    }


def site_indices(structure, symbol):
    return [i for i, site in enumerate(structure) if site.specie.symbol == symbol]


def calculate_site_environments(structure, reference, strategy):
    from pymatgen.analysis.chemenv.coordination_environments.coordination_geometry_finder import (
        LocalGeometryFinder,
    )
    from pymatgen.analysis.chemenv.coordination_environments.structure_environments import (
        LightStructureEnvironments,
    )

    finder = LocalGeometryFinder()
    finder.setup_structure(structure)
    structure_environments = finder.compute_structure_environments(
        only_cations=False,
        maximum_distance_factor=1.41,
        minimum_angle_factor=0.30,
    )
    light = LightStructureEnvironments.from_structure_environments(
        strategy=strategy,
        structure_environments=structure_environments,
    )
    sites = {
        "A": reference["A_site"],
        "B": reference["B_site"],
        "X": reference["X_site"],
    }
    result = {}
    for site_name, symbol in sites.items():
        indices = site_indices(structure, symbol)
        if not indices:
            raise ValueError(f"no structure sites found for {site_name}={symbol}")
        site_results = []
        for index in indices:
            envs = light.coordination_environments[index]
            site_results.append(best_environment(envs))
        representative = max(site_results, key=lambda env: env["fraction"])
        result[f"cn_{site_name}"] = representative["cn"]
        result[f"ce_{site_name}"] = representative["ce_symbol"]
        result[f"csm_{site_name}"] = representative["csm"]
        result[f"fraction_{site_name}"] = representative["fraction"]
        result[f"cn_{site_name}_all"] = ";".join(str(env["cn"]) for env in site_results)
        result[f"ce_{site_name}_all"] = json.dumps(site_results, separators=(",", ":"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=PROJECT_ROOT / "data" / "LITmp_AlkPnX.csv")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "data" / "coordination_reference_102_chemenv.csv")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--strategy", choices=["multi", "simple"], default="multi")
    args = parser.parse_args()

    try:
        from mp_api.client import MPRester
        from pymatgen.analysis.chemenv.coordination_environments.chemenv_strategies import (
            MultiWeightsChemenvStrategy,
            SimplestChemenvStrategy,
        )
    except ImportError as exc:
        raise SystemExit("Install mp-api and pymatgen in the active environment") from exc

    if args.strategy == "multi":
        strategy = MultiWeightsChemenvStrategy.stats_article_weights_parameters()
        method_label = "ChemEnv_MultiWeights"
    else:
        strategy = SimplestChemenvStrategy(
            distance_cutoff=1.4,
            angle_cutoff=0.3,
            continuous_symmetry_measure_cutoff=10.0,
        )
        method_label = "ChemEnv_Simplest"

    with args.reference.open(encoding="utf-8") as handle:
        data_lines = [line for line in handle if line.strip() and not line.lstrip().startswith(("#", '"#'))]
        references = list(csv.DictReader(data_lines, skipinitialspace=True))
    if args.limit is not None:
        references = references[:args.limit]

    rows = []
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
                "status": "ok",
                "error": "",
                "cn_method": method_label,
            }
            try:
                structure = mpr.get_structure_by_material_id(mp_id)
                row.update(calculate_site_environments(structure, reference, strategy))
            except Exception as exc:
                row["status"] = "failed"
                row["error"] = f"{type(exc).__name__}: {exc}"
                for site_name in ("A", "B", "X"):
                    for prefix in ("cn", "ce", "csm", "fraction"):
                        row[f"{prefix}_{site_name}"] = ""
                    row[f"cn_{site_name}_all"] = ""
                    row[f"ce_{site_name}_all"] = ""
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
