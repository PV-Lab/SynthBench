#!/usr/bin/env python3
"""Analyze cached MP structures with ChemEnv and CrystalNN locally.

Atom-count bounds are configurable. Checkpointed formula JSON files let the
same command resume safely after interruption; output directories are bound to
the cache path and atom limits recorded in an analysis manifest.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from pymatgen.core import Structure

from coordination_number_calculator.build_polymorph_reference import (
    chemenv_coordination,
    crystalnn_coordination,
    json_default,
    oxidation_states,
)
from synthbench.reference_composition import normalize_ternary
from synthbench.filters.data_tables import (
    SHANNON,
    shannon_radii_for_ion,
    shannon_radius_entry,
)



def show_progress(number, total, filename, status):
    width = 30
    completed = number - (1 if status == "analyzing" else 0)
    fraction = completed / total if total else 1
    filled = int(width * fraction)
    bar = "=" * filled + ">" + " " * max(0, width - filled - 1)
    line = f"[{bar}] {completed}/{total} ({fraction:6.1%}) {status}: {filename}"
    print(f"\r{line:<120}", end="", flush=True)
    if status != "analyzing":
        print()


def select_coordination_and_radii(coordination, elements, oxidation_states):
    """Use CrystalNN CN unless it emitted a radius warning; then use ChemEnv CN."""
    cnn = coordination["crystalnn"]
    chem = coordination["chemenv"]
    use_chem = (
        cnn["status"] != "ok"
        or bool(cnn.get("warnings"))
    ) and chem.get("status") == "ok"
    if use_chem:
        source = "ChemEnv_fallback"
    elif cnn["status"] == "ok":
        source = "CrystalNN"
    else:
        source = "CrystalNN_with_warning"
    selected = {}
    radii = {}
    for label, element in zip(("A", "B", "C"), elements):
        method = chem if use_chem else cnn
        site = method.get(f"{label}_site", {})
        cn = site.get("cn")
        selected[label] = {"element": element, "cn": cn, "source": source}
        charge = oxidation_states[label]
        available_radii = (
            shannon_radii_for_ion(element, charge) if charge is not None else []
        )
        possible_radii = [
            {"coordination_number": candidate_cn, "radius_A": radius}
            for candidate_cn, radius in available_radii
        ]
        if charge is None or not available_radii:
            radii[label] = {
                "element": element,
                "charge": charge,
                "cn": cn,
                "status": "unavailable",
                "radius_options": [],
            }
            continue
        if cn is not None:
            table_cn, radius = shannon_radius_entry(element, charge, int(cn))
            key = (element, charge, int(cn))
            radii[label] = {
                "element": element,
                "charge": charge,
                "cn": int(cn),
                "status": "exact" if key in SHANNON else "nearest_cn",
                "radius_options": [{"coordination_number": table_cn, "radius_A": radius}],
            }
        else:
            radii[label] = {
                "element": element,
                "charge": charge,
                "cn": None,
                "status": "all_cns",
                "radius_options": [
                    {"coordination_number": candidate_cn, "radius_A": radius}
                    for candidate_cn, radius in available_radii
                ],
            }
    return {"source": source, "coordination": selected, "shannon_radii": radii}


def should_skip_structure(path, min_atoms=0, max_atoms=None):
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False, None
    structure = raw.get("structure")
    if structure is None:
        return False, None
    try:
        size = len(Structure.from_dict(structure))
    except Exception:
        return False, None
    if max_atoms is not None and size > max_atoms:
        return True, size
    if size < min_atoms:
        return True, size
    return False, size


def analyze_one(path):
    raw = json.loads(path.read_text(encoding="utf-8"))
    normalized = normalize_ternary(raw["formula"])
    structure = Structure.from_dict(raw["structure"])
    ox = oxidation_states(normalized.formula)
    ox_by_element = {
        element: ox[label]
        for label, element in zip(("A", "B", "C"), normalized.elements)
        if ox[label] is not None
    }
    oxidation_state_status = "applied"
    if len(ox_by_element) != 3:
        oxidation_state_status = "incomplete_guess"
    else:
        structure = structure.copy()
        structure.add_oxidation_state_by_element(ox_by_element)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            chem = {"status": "ok", **chemenv_coordination(structure, normalized.elements)}
        chem_warnings = [str(item.message) for item in caught]
        if chem_warnings:
            chem["status"] = "ok_with_numerical_warning"
            chem["warnings"] = chem_warnings
    except Exception as exc:
        chem = {"status": "failed", "error": f"{type(exc).__name__}: {exc}"}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            cnn = {"status": "ok", **crystalnn_coordination(structure, normalized.elements)}
        crystal_warnings = [str(item.message) for item in caught]
        if crystal_warnings:
            cnn["status"] = "ok_with_radius_fallback"
            cnn["warnings"] = crystal_warnings
    except Exception as exc:
        cnn = {"status": "failed", "error": f"{type(exc).__name__}: {exc}"}
    coordination = {
        "primary_method": "ChemEnv_MultiWeights",
        "oxidation_state_status": oxidation_state_status,
        "oxidation_states_applied": ox_by_element,
        "chemenv": chem,
        "crystalnn": cnn,
    }
    coordination["effective"] = select_coordination_and_radii(
        coordination, normalized.elements, ox
    )
    return raw, normalized, coordination


def load_existing_records(out_dir):
    """Return (records_by_formula, completed_material_ids) from prior runs."""
    records = {}
    completed_ids = set()
    if not out_dir.exists():
        return records, completed_ids
    for path in out_dir.glob("*.json"):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        formula = record.get("reduced_formula")
        if not formula:
            continue
        records[formula] = record
        for poly in record.get("polymorphs", []):
            if poly.get("material_id"):
                completed_ids.add(poly["material_id"])
    return records, completed_ids


def write_manifest(path, settings, status, *, total=0, completed=0, skipped=0, failures=0):
    payload = {
        **settings,
        "status": status,
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "input_material_ids": total,
        "completed_material_ids": completed,
        "skipped_material_ids": skipped,
        "failed_material_ids": failures,
    }
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def main():
    here = REPOSITORY_ROOT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=here / "data" / "mp_polymorph_cache")
    parser.add_argument("--out-dir", type=Path, default=here / "data" / "icsd_polymorph_reference_json_range")
    parser.add_argument("--workers", type=int, default=1,
                        help="reserved for process-level parallelism; use 1 for deterministic baseline")
    parser.add_argument("--material-id", default=None,
                        help="analyze only one cached MP material, for example mp-579560")
    parser.add_argument("--min-atoms", type=int, default=0,
                        help="minimum number of atoms in a structure to analyze")
    parser.add_argument("--max-atoms", type=int, default=20,
                        help="maximum number of atoms in a structure to analyze; files above this are skipped")
    parser.add_argument("--fresh", action="store_true",
                        help="start only in a new/empty output directory; use another --out-dir for a fresh run")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    manifest_path = args.out_dir / "analysis_manifest.json"
    settings = {
        "cache_dir": str(args.cache_dir.resolve()),
        "minimum_atoms": args.min_atoms,
        "maximum_atoms": args.max_atoms,
    }
    existing_json = [path for path in args.out_dir.glob("*.json")
                     if path.name != manifest_path.name]
    if args.fresh and existing_json:
        raise SystemExit("--fresh will not overwrite existing outputs; choose a new --out-dir")
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        mismatches = [key for key, value in settings.items()
                      if previous.get(key) != value]
        if mismatches:
            changed = ", ".join(mismatches)
            raise SystemExit(
                f"Output directory is already configured with different {changed}. "
                "Choose a new --out-dir to keep atom ranges separate."
            )
    elif existing_json and not args.fresh:
        raise SystemExit(
            "Output directory contains JSON records but no range manifest. "
            "Choose a new --out-dir, or use --fresh only with an empty directory."
        )
    write_manifest(manifest_path, settings, "running")

    files = sorted(args.cache_dir.glob("mp-*.json"))
    if args.material_id:
        files = [path for path in files if path.stem == args.material_id]

    existing_records, completed_ids = ({}, set()) if args.fresh else load_existing_records(args.out_dir)
    if not args.material_id:
        pending_files = [path for path in files if path.stem not in completed_ids]
        print(f"Cached polymorph files: {len(files)}; already analyzed: "
              f"{len(completed_ids)}; pending: {len(pending_files)}", flush=True)
        files = pending_files
    else:
        print(f"Cached polymorph files selected: {len(files)}", flush=True)

    grouped = defaultdict(lambda: {"polymorphs": []})
    for formula, record in existing_records.items():
        grouped[formula] = record
    failures = 0
    skipped = 0
    newly_completed = 0
    for number, path in enumerate(files, 1):
        skip, atom_count = should_skip_structure(path, min_atoms=args.min_atoms, max_atoms=args.max_atoms)
        if skip:
            skipped += 1
            if atom_count is not None:
                if atom_count < args.min_atoms:
                    reason = f"{atom_count} atoms is below min of {args.min_atoms}"
                else:
                    reason = f"{atom_count} atoms exceeds max of {args.max_atoms}"
                print(f"\nSkipping {path.name}: {reason}", flush=True)
            continue

        try:
            show_progress(number, len(files), path.name, "analyzing")
            raw, normalized, coordination = analyze_one(path)
            record = grouped[normalized.formula]
            if not record["polymorphs"]:
                ox = oxidation_states(normalized.formula)
                record.update({
                    "chem_class": normalized.chem_class,
                    "structure_type": None,
                    "reduced_formula": normalized.reduced_formula,
                    "stoich_key": normalized.stoich_key,
                    "element_A": normalized.elements[0],
                    "element_B": normalized.elements[1],
                    "element_C": normalized.elements[2],
                    "ox_A": ox["A"], "ox_B": ox["B"], "ox_C": ox["C"],
                    "icsd_ids": raw.get("icsd_ids", []),
                    "icsd_positive": True,
                })
            polymorph = {key: raw.get(key) for key in (
                "material_id", "energy_above_hull_eV", "band_gap_eV", "symmetry")}
            polymorph["structure_type"] = None
            polymorph["cation_ordering"] = None
            polymorph["coordination"] = coordination
            polymorph["calculation_metadata"] = {
                "structure_source": "Materials_Project_cache",
                "analysis_software": "pymatgen",
                "oxidation_state_status": coordination["oxidation_state_status"],
                "oxidation_states_applied": coordination["oxidation_states_applied"],
            }
            record["polymorphs"].append(polymorph)
            record["n_polymorphs"] = len(record["polymorphs"])
            filename = record["reduced_formula"].replace("/", "_") + ".json"
            (args.out_dir / filename).write_text(
                json.dumps(record, indent=2, default=json_default) + "\n",
                encoding="utf-8",
            )
            newly_completed += 1
            show_progress(number, len(files), path.name, "completed")
        except Exception as exc:
            failures += 1
            show_progress(number, len(files), path.name, "failed")
            print(f"Failed {path.name}: {type(exc).__name__}: {exc}", flush=True)
        if number % 100 == 0 or number == len(files):
            print(f"Analyzed {number}/{len(files)} cached polymorphs; skipped={skipped}", flush=True)
            completed_total = len(completed_ids) + newly_completed
            write_manifest(manifest_path, settings, "running", total=len(files),
                           completed=completed_total, skipped=skipped, failures=failures)

    for formula, record in grouped.items():
        record["n_polymorphs"] = len(record["polymorphs"])
        filename = record["reduced_formula"].replace("/", "_") + ".json"
        (args.out_dir / filename).write_text(
            json.dumps(record, indent=2, default=json_default) + "\n", encoding="utf-8"
        )
        completed_total = len(completed_ids) + newly_completed
        write_manifest(manifest_path, settings, "complete", total=len(files),
                 completed=completed_total, skipped=skipped, failures=failures)
        print(f"Wrote {len(grouped)} compound records; completed={completed_total}; "
            f"skipped={skipped}; failures={failures}; manifest={manifest_path}")


if __name__ == "__main__":
    main()
