#!/usr/bin/env python3
"""Count cached structures by number of atomic sites."""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def site_range(site_count: int) -> str:
    if site_count < 30:
        return "<30"
    lower = 30 + ((site_count - 30) // 20) * 20
    upper = lower + 19
    return f"{lower}-{upper}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "mp_polymorph_cache",
        help="directory containing cached mp-*.json files",
    )
    args = parser.parse_args()

    counts = Counter()
    invalid = 0
    files = sorted(args.cache_dir.glob("mp-*.json"))

    for path in files:
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            site_count = len(record["structure"]["sites"])
        except (OSError, json.JSONDecodeError, KeyError, TypeError):
            invalid += 1
            continue
        counts[site_range(site_count)] += 1

    def sort_key(label: str) -> tuple[int, int]:
        if label == "<30":
            return (0, 0)
        return (1, int(label.split("-")[0]))

    print(f"Total cache files: {len(files)}")
    for label in sorted(counts, key=sort_key):
        print(f"{label}: {counts[label]}")
    if invalid:
        print(f"Invalid or incomplete files: {invalid}")


if __name__ == "__main__":
    main()
