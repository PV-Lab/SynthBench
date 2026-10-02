#!/usr/bin/env python3
"""Retrieve MP polymorph inputs into one local JSON cache per material ID."""
from __future__ import annotations

import argparse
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--cache-dir", type=Path, default=PROJECT_ROOT / "data" / "mp_polymorph_cache")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--fresh", action="store_true")
    args = parser.parse_args()

    from mp_api.client import MPRester

    df = pd.read_parquet(args.parquet)
    df = df[(df.nelements.astype(int) == 3) & df.icsd_positive_any.astype(bool)]
    if args.limit is not None:
        df = df.head(args.limit)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    metadata = {}
    for _, row in df.iterrows():
        try:
            normalized = normalize_ternary(str(row.formula_pretty))
        except ValueError:
            continue
        for material_id in as_list(row.material_ids):
            metadata[material_id] = {
                "formula": normalized.formula,
                "reduced_formula": normalized.reduced_formula,
                "chem_class": normalized.chem_class,
                "element_A": normalized.elements[0],
                "element_B": normalized.elements[1],
                "element_C": normalized.elements[2],
                "icsd_ids": as_list(row.icsd_ids_all),
                "icsd_positive": True,
            }

    pending = [mid for mid in sorted(metadata)
               if args.fresh or not (args.cache_dir / f"{mid}.json").exists()]
    print(f"MP IDs: {len(metadata)}; cached: {len(metadata) - len(pending)}; pending: {len(pending)}", flush=True)
    with MPRester() as mpr:
        for start in range(0, len(pending), args.batch_size):
            batch = pending[start:start + args.batch_size]
            docs = None
            for attempt in range(1, args.retries + 1):
                try:
                    docs = mpr.materials.summary.search(
                        material_ids=batch,
                        fields=["material_id", "structure", "symmetry", "energy_above_hull", "band_gap"],
                    )
                    break
                except Exception as exc:
                    print(f"Batch failed attempt {attempt}/{args.retries}: {exc}", flush=True)
            if docs is None:
                print(f"Skipped batch {start + 1}-{start + len(batch)}", flush=True)
                continue
            returned = {str(doc.material_id): doc for doc in docs}
            for material_id in batch:
                doc = returned.get(material_id)
                if doc is None or doc.structure is None:
                    continue
                record = dict(metadata[material_id])
                record.update({
                    "material_id": material_id,
                    "structure": doc.structure.as_dict(),
                    "symmetry": doc.symmetry.model_dump() if hasattr(doc.symmetry, "model_dump") else str(doc.symmetry),
                    "energy_above_hull_eV": getattr(doc, "energy_above_hull", None),
                    "band_gap_eV": getattr(doc, "band_gap", None),
                })
                (args.cache_dir / f"{material_id}.json").write_text(
                    json.dumps(record, indent=2, default=str) + "\n", encoding="utf-8"
                )
            print(f"Cached {min(start + len(batch), len(pending))}/{len(pending)} pending MP IDs", flush=True)

    print(f"Cache directory: {args.cache_dir}")


if __name__ == "__main__":
    main()
