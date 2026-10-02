#!/usr/bin/env python3
"""Calculate coordination environments with ChemEnv and CrystalNN.

ChemEnv MultiWeights is the primary assignment. CrystalNN is calculated on the
same MP structure as a practical cross-check and fallback. Structures are
retrieved once per compound and are not written to disk.
"""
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


def parse_cn(ce_symbol: str) -> int:
    match = re.search(r":(\d+)$", ce_symbol or "")
    if not match:
        raise ValueError(f"cannot parse coordination number from {ce_symbol!r}")
    return int(match.group(1))


def best_chemenv(environments):
    valid = [env for env in (environments or []) if env.get("ce_symbol")]
    if not valid:
        raise ValueError("ChemEnv found no named environment")
    best = max(valid, key=lambda env: float(env.get("ce_fraction", 0.0)))
    return {
        "cn": parse_cn(best["ce_symbol"]),
        "geometry": best["ce_symbol"],
        "csm": float(best["csm"]) if best.get("csm") is not None else "",
        "fraction": float(best.get("ce_fraction", 1.0)),
        "all": json.dumps(valid, separators=(",", ":")),
    }


def site_indices(structure, element):
    return [i for i, site in enumerate(structure) if site.specie.symbol == element]


def representative(values):
    from collections import Counter
    return Counter(values).most_common(1)[0][0]


def run_chemenv(structure, reference, strategy):
    from pymatgen.analysis.chemenv.coordination_environments.coordination_geometry_finder import (
        LocalGeometryFinder,
    )
    from pymatgen.analysis.chemenv.coordination_environments.structure_environments import (
        LightStructureEnvironments,
    )

    finder = LocalGeometryFinder()
    finder.setup_structure(structure)
    environments = finder.compute_structure_environments(
        only_cations=False,
        maximum_distance_factor=1.41,
        minimum_angle_factor=0.30,
    )
    light = LightStructureEnvironments.from_structure_environments(
        strategy=strategy,
        structure_environments=environments,
    )
    result = {}
    for site_name in ("A", "B", "X"):
        element = reference[f"{site_name}_site"]
        indices = site_indices(structure, element)
        if not indices:
            raise ValueError(f"no structure sites found for {site_name}={element}")
        site_results = [best_chemenv(light.coordination_environments[i]) for i in indices]
        best = max(site_results, key=lambda item: item["fraction"])
        result[f"chemenv_cn_{site_name}"] = best["cn"]
        result[f"chemenv_geometry_{site_name}"] = best["geometry"]
        result[f"chemenv_csm_{site_name}"] = best["csm"]
        result[f"chemenv_fraction_{site_name}"] = best["fraction"]
        result[f"chemenv_cn_{site_name}_all"] = ";".join(str(item["cn"]) for item in site_results)
        result[f"chemenv_all_{site_name}"] = json.dumps(site_results, separators=(",", ":"))
    return result


def run_crystalnn(structure, reference, crystal_nn):
    result = {}
    for site_name in ("A", "B", "X"):
        element = reference[f"{site_name}_site"]
        indices = site_indices(structure, element)
        if not indices:
            raise ValueError(f"no structure sites found for {site_name}={element}")
        values = [crystal_nn.get_cn(structure, i) for i in indices]
        if any(value is None or value <= 0 for value in values):
            raise ValueError(f"unresolved CrystalNN CN for {site_name}={element}: {values}")
        rounded = [int(round(value)) for value in values]
        result[f"crystalnn_cn_{site_name}"] = representative(rounded)
        result[f"crystalnn_cn_{site_name}_all"] = ";".join(str(value) for value in rounded)
    return result


def load_references(path: Path, limit: int | None):
    with path.open(encoding="utf-8") as handle:
        lines = [line for line in handle if line.strip() and not line.lstrip().startswith(("#", '"#'))]
        rows = list(csv.DictReader(lines, skipinitialspace=True))
    return rows[:limit] if limit is not None else rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=PROJECT_ROOT / "data" / "LITmp_AlkPnX.csv")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "data" / "coordination_platform_102.csv")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()

    try:
        from mp_api.client import MPRester
        from pymatgen.analysis.chemenv.coordination_environments.chemenv_strategies import (
            MultiWeightsChemenvStrategy,
        )
        from pymatgen.analysis.local_env import CrystalNN
    except ImportError as exc:
        raise SystemExit("Install mp-api and pymatgen in the active environment") from exc

    references = load_references(args.reference, args.limit)
    strategy = MultiWeightsChemenvStrategy.stats_article_weights_parameters()
    crystal_nn = CrystalNN()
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
                "ox_X": reference["ox_X"],
                "structure_status": "ok",
                "chemenv_status": "ok",
                "crystalnn_status": "ok",
                "error": "",
            }
            try:
                structure = mpr.get_structure_by_material_id(mp_id)
                try:
                    row.update(run_chemenv(structure, reference, strategy))
                except Exception as exc:
                    row["chemenv_status"] = "failed"
                    row["error"] += f"ChemEnv: {type(exc).__name__}: {exc} | "
                try:
                    row.update(run_crystalnn(structure, reference, crystal_nn))
                except Exception as exc:
                    row["crystalnn_status"] = "failed"
                    row["error"] += f"CrystalNN: {type(exc).__name__}: {exc}"
            except Exception as exc:
                row["structure_status"] = "failed"
                row["chemenv_status"] = "not_run"
                row["crystalnn_status"] = "not_run"
                row["error"] = f"Structure: {type(exc).__name__}: {exc}"
            rows.append(row)
            print(
                f"[{number}/{len(references)}] {formula} {mp_id}: "
                f"structure={row['structure_status']} "
                f"ChemEnv={row['chemenv_status']} CrystalNN={row['crystalnn_status']}",
                flush=True,
            )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        fields = list(rows[0])
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {args.out}")
    print("Structures:", sum(row["structure_status"] == "ok" for row in rows), "/", len(rows))
    print("ChemEnv:", sum(row["chemenv_status"] == "ok" for row in rows), "/", len(rows))
    print("CrystalNN:", sum(row["crystalnn_status"] == "ok" for row in rows), "/", len(rows))


if __name__ == "__main__":
    main()
