#!/usr/bin/env python3
"""Build a coordination-enriched reference from ICSD-positive MP ternaries.

Three-stage workflow:
  1. Select ICSD-positive ternaries from the MP parquet.
  2. Retrieve MP structures and calculate ChemEnv MultiWeights CNs, with
     CrystalNN as a fallback/cross-check.
  3. Write a structure-enriched reference for later class/stoichiometry/X/B-charge
     grouping and coordination-aware R2 evaluation.

The output is resumable: completed rows in --out are skipped on later runs.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import pandas as pd

from synthbench.filters.base import assign_sites, stoichiometry_vector


def representative(values):
    return Counter(values).most_common(1)[0][0] if values else None


def site_indices(structure, element):
    return [i for i, site in enumerate(structure) if site.specie.symbol == element]


def load_existing(path):
    if not path.exists():
        return {}
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["mp_id"]: row for row in csv.DictReader(handle)}


def write_rows(path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({field: row.get(field, "") for field in fields} for row in rows)


def best_chemenv(environments):
    import re
    valid = [e for e in (environments or []) if e.get("ce_symbol")]
    if not valid:
        raise ValueError("ChemEnv found no named environment")
    best = max(valid, key=lambda e: float(e.get("ce_fraction", 0)))
    match = re.search(r":(\d+)$", best["ce_symbol"])
    if not match:
        raise ValueError(f"cannot parse {best['ce_symbol']}")
    return int(match.group(1)), best["ce_symbol"], float(best.get("csm", "nan"))


def calculate(reference, structure, strategy, crystal_nn):
    from pymatgen.analysis.chemenv.coordination_environments.coordination_geometry_finder import LocalGeometryFinder
    from pymatgen.analysis.chemenv.coordination_environments.structure_environments import LightStructureEnvironments

    finder = LocalGeometryFinder()
    finder.setup_structure(structure)
    environments = finder.compute_structure_environments(
        only_cations=False, maximum_distance_factor=1.41, minimum_angle_factor=0.30,
    )
    light = LightStructureEnvironments.from_structure_environments(
        strategy=strategy, structure_environments=environments,
    )
    result = {}
    for site_name in ("A", "B", "X"):
        element = reference[f"{site_name}_site"]
        indices = site_indices(structure, element)
        if not indices:
            raise ValueError(f"no sites for {site_name}={element}")
        chem_values = []
        crystal_values = []
        for index in indices:
            try:
                chem_values.append(best_chemenv(light.coordination_environments[index]))
            except Exception:
                pass
            try:
                value = crystal_nn.get_cn(structure, index)
                if value is not None and value > 0:
                    crystal_values.append(int(round(value)))
            except Exception:
                pass
        if chem_values:
            best = Counter((cn, geometry) for cn, geometry, _ in chem_values).most_common(1)[0][0]
            result[f"chemenv_cn_{site_name}"] = best[0]
            result[f"chemenv_geometry_{site_name}"] = best[1]
            result[f"chemenv_csm_{site_name}"] = representative([x[2] for x in chem_values if x[0] == best[0]])
        else:
            result[f"chemenv_cn_{site_name}"] = ""
            result[f"chemenv_geometry_{site_name}"] = ""
            result[f"chemenv_csm_{site_name}"] = ""
        result[f"crystalnn_cn_{site_name}"] = representative(crystal_values) or ""
        result[f"chemenv_cn_{site_name}_all"] = ";".join(str(x[0]) for x in chem_values)
        result[f"crystalnn_cn_{site_name}_all"] = ";".join(str(x) for x in crystal_values)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "data" / "icsd_coordination_reference.csv")
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()

    try:
        from mp_api.client import MPRester
        from pymatgen.analysis.chemenv.coordination_environments.chemenv_strategies import MultiWeightsChemenvStrategy
        from pymatgen.analysis.local_env import CrystalNN
    except ImportError as exc:
        raise SystemExit("Install mp-api and pymatgen in the active environment") from exc

    df = pd.read_parquet(args.parquet)
    df = df[(df["nelements"].astype(int) == 3) & df["icsd_positive_any"].astype(bool)]
    if args.limit is not None:
        df = df.head(args.limit)

    references = {}
    for _, row in df.iterrows():
        ids = row["material_ids"]
        if isinstance(ids, str):
            ids = [ids]
        if ids is None or len(ids) == 0:
            continue
        mp_id = str(ids[0])
        formula = str(row["formula_pretty"])
        try:
            sites = assign_sites(formula)
            site_fields = {
                f"{site}_site": sites[site][0]
                for site in ("A", "B", "X")
            }
            site_fields.update({
                f"stoich_{site}": sites[site][1]
                for site in ("A", "B", "X")
            })
        except ValueError as exc:
            references[mp_id] = {
                "formula": formula, "mp_id": mp_id,
                "icsd_ids": str(row.get("icsd_ids_all", "")),
                "structure_status": "failed", "chemenv_status": "not_run",
                "crystalnn_status": "not_run", "error": str(exc),
            }
            continue
        references[mp_id] = {
            "formula": formula, "mp_id": mp_id,
            "icsd_ids": str(row.get("icsd_ids_all", "")),
            "nelements": 3, **site_fields,
        }

    existing = load_existing(args.out)
    pending = [r for mp_id, r in references.items()
               if r.get("A_site") and
               (mp_id not in existing or existing[mp_id].get("structure_status") != "ok")]
    print(f"ICSD-positive ternaries: {len(references)}; site-classifiable: "
          f"{sum(bool(r.get('A_site')) for r in references.values())}; "
          f"pending structures: {len(pending)}")

    strategy = MultiWeightsChemenvStrategy.stats_article_weights_parameters()
    crystal_nn = CrystalNN()
    with MPRester() as mpr:
        for start in range(0, len(pending), args.batch_size):
            batch = pending[start:start + args.batch_size]
            ids = [r["mp_id"] for r in batch]
            docs = mpr.materials.summary.search(material_ids=ids, fields=["material_id", "structure"])
            structures = {str(doc.material_id): doc.structure for doc in docs}
            for reference in batch:
                row = dict(reference)
                structure = structures.get(reference["mp_id"])
                row.update({"structure_status": "ok" if structure is not None else "failed",
                            "chemenv_status": "failed", "crystalnn_status": "failed", "error": ""})
                if structure is None:
                    row["error"] = "MP structure not returned"
                else:
                    try:
                        values = calculate(reference, structure, strategy, crystal_nn)
                        row.update(values)
                        row["chemenv_status"] = "ok" if all(row[f"chemenv_cn_{s}"] != "" for s in "ABX") else "failed"
                        row["crystalnn_status"] = "ok" if all(row[f"crystalnn_cn_{s}"] != "" for s in "ABX") else "failed"
                    except Exception as exc:
                        row["error"] = f"{type(exc).__name__}: {exc}"
                existing[reference["mp_id"]] = row
            ordered = [existing[mp_id] for mp_id in references]
            write_rows(args.out, ordered)
            print(f"Processed {min(start + len(batch), len(pending))}/{len(pending)} pending; wrote {args.out}", flush=True)

    ordered = [existing[mp_id] for mp_id in references]
    write_rows(args.out, ordered)
    print("Structures ok:", sum(r.get("structure_status") == "ok" for r in ordered), "/", len(ordered))
    print("ChemEnv ok:", sum(r.get("chemenv_status") == "ok" for r in ordered), "/", len(ordered))
    print("CrystalNN ok:", sum(r.get("crystalnn_status") == "ok" for r in ordered), "/", len(ordered))


if __name__ == "__main__":
    main()
