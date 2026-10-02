#!/usr/bin/env python3
"""Build polymorph-aware ICSD-positive reference JSON from MP IDs.

One JSON record is written per chemical composition. Each MP material ID gets
its own polymorph record, including MP properties and structure-derived
CrystalNN coordination for formula-order A/B/C components.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import pandas as pd

from synthbench.reference_composition import normalize_ternary


def json_default(value):
    """Convert pymatgen/API enum and NumPy scalar values for JSON output."""
    if hasattr(value, "value"):
        return value.value
    if hasattr(value, "item"):
        return value.item()
    return str(value)


def as_list(value):
    if isinstance(value, str):
        return [value]
    if value is None:
        return []
    return [str(item) for item in value]


def load_existing_records(out_dir):
    records = {}
    if not out_dir.exists():
        return records
    for path in out_dir.glob("*.json"):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            key = record.get("reduced_formula") or record.get("formula")
            if key:
                records[key] = record
        except (OSError, json.JSONDecodeError):
            continue
    return records


def save_records(out_dir, records):
    out_dir.mkdir(parents=True, exist_ok=True)
    for record in records.values():
        output_record = {key: value for key, value in record.items()
                         if key != "_material_ids"}
        output_record["n_polymorphs"] = len(output_record.get("polymorphs", []))
        filename = output_record["reduced_formula"].replace("/", "_") + ".json"
        (out_dir / filename).write_text(
            json.dumps(output_record, indent=2, sort_keys=False, default=json_default) + "\n",
            encoding="utf-8",
        )


def get_attr(obj, name, default=None):
    value = getattr(obj, name, default)
    return default if value is None else value


def symmetry_fields(doc):
    symmetry = get_attr(doc, "symmetry")
    if symmetry is None:
        return {
            "space_group_symbol": None,
            "space_group_number": None,
            "international_number": None,
            "hall_symbol": None,
            "point_group": None,
            "crystal_system": None,
            "symmetry_origin": None,
        }
    return {
        "space_group_symbol": str(get_attr(symmetry, "symbol")) if get_attr(symmetry, "symbol") is not None else None,
        "space_group_number": get_attr(symmetry, "number"),
        "international_number": get_attr(symmetry, "number"),
        "hall_symbol": get_attr(symmetry, "hall_symbol", get_attr(symmetry, "hall")),
        "point_group": get_attr(symmetry, "point_group"),
        "crystal_system": json_default(get_attr(symmetry, "crystal_system")) if get_attr(symmetry, "crystal_system") is not None else None,
        "symmetry_origin": get_attr(symmetry, "origin_choice", get_attr(symmetry, "choice")),
    }


def lattice_fields(structure):
    if structure is None:
        return {"a": None, "b": None, "c": None, "alpha": None,
                "beta": None, "gamma": None, "volume": None}
    lattice = structure.lattice
    return {
        "a": float(lattice.a), "b": float(lattice.b), "c": float(lattice.c),
        "alpha": float(lattice.alpha), "beta": float(lattice.beta),
        "gamma": float(lattice.gamma), "volume": float(lattice.volume),
    }


def crystalnn_coordination(structure, elements):
    from pymatgen.analysis.local_env import CrystalNN

    crystalnn_parameters = {
        "weighted_cn": False,
        "cation_anion": False,
        "distance_cutoffs": [0.5, 1.0],
        "x_diff_weight": 3.0,
        "porous_adjustment": True,
        "search_cutoff_A": 7.0,
    }
    cnn = CrystalNN(**{
        "weighted_cn": crystalnn_parameters["weighted_cn"],
        "cation_anion": crystalnn_parameters["cation_anion"],
        "distance_cutoffs": tuple(crystalnn_parameters["distance_cutoffs"]),
        "x_diff_weight": crystalnn_parameters["x_diff_weight"],
        "porous_adjustment": crystalnn_parameters["porous_adjustment"],
        "search_cutoff": crystalnn_parameters["search_cutoff_A"],
    })
    result = {
        "cn_method": "CrystalNN",
        "cn_parameters": crystalnn_parameters,
    }
    for label, element in zip(("A", "B", "C"), elements):
        indices = [i for i, site in enumerate(structure)
                   if site.specie.symbol == element]
        values = []
        neighbors_all = []
        for index in indices:
            value = cnn.get_cn(structure, index)
            if value is not None and value > 0:
                values.append(int(round(value)))
            neighbor_records = []
            for neighbor in cnn.get_nn_info(structure, index):
                neighbor_site = neighbor.get("site")
                neighbor_records.append({
                    "element": neighbor_site.specie.symbol if neighbor_site is not None else None,
                    "site_index": neighbor.get("site_index"),
                    "distance_A": float(neighbor["distance"]) if neighbor.get("distance") is not None else None,
                    "weight": float(neighbor["weight"]) if neighbor.get("weight") is not None else None,
                })
            neighbors_all.append(neighbor_records)
        result[f"{label}_site"] = {
            "cn": max(set(values), key=values.count) if values else None,
            "cn_all": values,
            "element": element,
            "coordinating_elements_all": [
                [neighbor["element"] for neighbor in records]
                for records in neighbors_all
            ],
            "neighbors_all": neighbors_all,
        }
    return result


def chemenv_coordination(structure, elements):
    from pymatgen.analysis.chemenv.coordination_environments.chemenv_strategies import (
        MultiWeightsChemenvStrategy,
    )
    from pymatgen.analysis.chemenv.coordination_environments.coordination_geometry_finder import (
        LocalGeometryFinder,
    )
    from pymatgen.analysis.chemenv.coordination_environments.structure_environments import (
        LightStructureEnvironments,
    )

    parameters = {
        "strategy": "MultiWeightsChemenvStrategy.stats_article_weights_parameters",
        "maximum_distance_factor": 1.41,
        "minimum_angle_factor": 0.30,
        "only_cations": False,
    }
    finder = LocalGeometryFinder()
    finder.setup_structure(structure)
    environments = finder.compute_structure_environments(
        only_cations=parameters["only_cations"],
        maximum_distance_factor=parameters["maximum_distance_factor"],
        minimum_angle_factor=parameters["minimum_angle_factor"],
    )
    light = LightStructureEnvironments.from_structure_environments(
        strategy=MultiWeightsChemenvStrategy.stats_article_weights_parameters(),
        structure_environments=environments,
    )
    result = {"cn_method": "ChemEnv_MultiWeights", "cn_parameters": parameters}
    for label, element in zip(("A", "B", "C"), elements):
        indices = [i for i, site in enumerate(structure)
                   if site.specie.symbol == element]
        site_values = []
        for index in indices:
            valid = [env for env in (light.coordination_environments[index] or [])
                     if env.get("ce_symbol")]
            if not valid:
                continue
            best = max(valid, key=lambda env: float(env.get("ce_fraction", 0.0)))
            match = re.search(r":(\d+)$", best["ce_symbol"])
            if match:
                site_values.append({
                    "cn": int(match.group(1)),
                    "polyhedra": best["ce_symbol"],
                    "csm": float(best["csm"]) if best.get("csm") is not None else None,
                    "fraction": float(best.get("ce_fraction", 1.0)),
                })
        cn_values = [value["cn"] for value in site_values]
        result[f"{label}_site"] = {
            "element": element,
            "cn": max(set(cn_values), key=cn_values.count) if cn_values else None,
            "cn_all": cn_values,
            "polyhedra_all": [value["polyhedra"] for value in site_values],
            "csm_all": [value["csm"] for value in site_values],
            "fraction_all": [value["fraction"] for value in site_values],
        }
    return result


def coordination(structure, elements):
    result = {"primary_method": "ChemEnv_MultiWeights"}
    try:
        result["chemenv"] = {"status": "ok", **chemenv_coordination(structure, elements)}
    except Exception as exc:
        result["chemenv"] = {
            "status": "failed",
            "error": f"{type(exc).__name__}: {exc}",
        }
    try:
        result["crystalnn"] = {"status": "ok", **crystalnn_coordination(structure, elements)}
    except Exception as exc:
        result["crystalnn"] = {
            "status": "failed",
            "error": f"{type(exc).__name__}: {exc}",
        }
    return result


def oxidation_states(formula):
    from pymatgen.core import Composition

    guesses = Composition(formula).oxi_state_guesses()
    if not guesses:
        return {"A": None, "B": None, "C": None}
    guess = guesses[0]
    normalized = normalize_ternary(formula)
    return {label: int(round(guess[element])) if element in guess else None
            for label, element in zip(("A", "B", "C"), normalized.elements)}


def polymorph_record(doc, normalized):
    from importlib.metadata import PackageNotFoundError, version

    try:
        pymatgen_version = version("pymatgen")
    except PackageNotFoundError:
        pymatgen_version = "unknown"

    material_id = str(get_attr(doc, "material_id"))
    structure = get_attr(doc, "structure")
    record = {
        "material_id": material_id,
        **symmetry_fields(doc),
        "lattice": lattice_fields(structure),
        "energy_above_hull_eV": get_attr(doc, "energy_above_hull"),
        "is_stable": get_attr(doc, "energy_above_hull") is not None and float(get_attr(doc, "energy_above_hull")) <= 1e-8,
        "band_gap_eV": get_attr(doc, "band_gap"),
        "structure_type": None,
        "cation_ordering": None,
        "calculation_metadata": {
            "structure_source": "Materials_Project_API",
            "software": "pymatgen",
            "pymatgen_version": pymatgen_version,
        },
        "coordination": coordination(structure, normalized.elements) if structure is not None else None,
    }
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "data" / "icsd_polymorph_reference_json")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--fresh", action="store_true",
                        help="ignore existing JSON records in --out-dir")
    parser.add_argument("--retries", type=int, default=3,
                        help="retries for transient Materials Project batch failures")
    args = parser.parse_args()

    try:
        from mp_api.client import MPRester
    except ImportError as exc:
        raise SystemExit("Install mp-api and pymatgen in the active environment") from exc

    df = pd.read_parquet(args.parquet)
    df = df[(df["nelements"].astype(int) == 3) & df["icsd_positive_any"].astype(bool)]
    if args.limit is not None:
        df = df.head(args.limit)

    records = {}
    formula_by_material_id = {}
    for _, row in df.iterrows():
        try:
            normalized = normalize_ternary(str(row["formula_pretty"]))
        except ValueError:
            continue
        material_ids = as_list(row.get("material_ids"))
        for material_id in material_ids:
            formula_by_material_id[material_id] = normalized.formula
        ox = oxidation_states(normalized.formula)
        records[normalized.formula] = {
            "chem_class": normalized.chem_class,
            "structure_type": None,
            "reduced_formula": normalized.reduced_formula,
            "stoich_key": normalized.stoich_key,
            "element_A": normalized.elements[0],
            "element_B": normalized.elements[1],
            "element_C": normalized.elements[2],
            "ox_A": ox["A"], "ox_B": ox["B"], "ox_C": ox["C"],
            "n_polymorphs": int(row["n_polymorphs"]),
            "icsd_ids": as_list(row.get("icsd_ids_all")),
            "icsd_positive": True,
            "polymorphs": [],
        }
        records[normalized.formula]["_material_ids"] = material_ids

    if not args.fresh:
        existing = load_existing_records(args.out_dir)
        for formula, existing_record in existing.items():
            if formula in records and existing_record.get("polymorphs"):
                existing_record["_material_ids"] = records[formula]["_material_ids"]
                records[formula] = existing_record

    with MPRester() as mpr:
        material_ids = sorted({mp_id for record in records.values()
                       for mp_id in record["_material_ids"]})
        completed_ids = {
            str(poly["material_id"])
            for record in records.values()
            for poly in record.get("polymorphs", [])
            if poly.get("material_id")
        }
        pending_ids = [material_id for material_id in material_ids
                       if material_id not in completed_ids]
        print(f"MP polymorph IDs: {len(material_ids)}; already complete: "
              f"{len(completed_ids)}; pending: {len(pending_ids)}", flush=True)
        for start in range(0, len(pending_ids), args.batch_size):
            batch = pending_ids[start:start + args.batch_size]
            docs = None
            last_error = None
            for attempt in range(1, args.retries + 1):
                try:
                    docs = mpr.materials.summary.search(
                        material_ids=batch,
                        fields=["material_id", "structure", "symmetry", "energy_above_hull", "band_gap"],
                    )
                    break
                except Exception as exc:
                    last_error = exc
                    print(f"Batch {start + 1}-{start + len(batch)} failed "
                          f"(attempt {attempt}/{args.retries}): {exc}", flush=True)
            if docs is None:
                print(f"Skipping failed batch after {args.retries} attempts: {last_error}", flush=True)
                continue
            for doc in docs:
                formula = formula_by_material_id.get(str(doc.material_id))
                if formula is not None:
                    records[formula]["polymorphs"].append(
                        polymorph_record(doc, normalize_ternary(formula))
                    )
            save_records(args.out_dir, records)
            done = min(start + len(batch), len(pending_ids)) + len(completed_ids)
            print(f"Retrieved/checkpointed {done}/{len(material_ids)} MP IDs", flush=True)

    save_records(args.out_dir, records)
    print(f"Wrote {len(records)} compound records to {args.out_dir}")


if __name__ == "__main__":
    main()
