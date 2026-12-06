#!/usr/bin/env python3
"""Download the Imperial Shannon table and audit the Shannon rows of data/ionic_radii.csv.

Only rows whose source is the Imperial database are compared; literature values for
ions Shannon does not list (e.g. Sn2+) are reported separately. The project table is
never modified: the fresh download is written to output_data/ for inspection.
"""
from __future__ import annotations

import csv
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import urlopen

import sys

URL = "http://abulafia.mt.ic.ac.uk/shannon/radius.php"
HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
LOCAL_TABLE = PROJECT_ROOT / "data" / "ionic_radii.csv"
SOURCE_OUT = PROJECT_ROOT / "output_data" / "shannon_radii_download.csv"
DIFF_OUT = PROJECT_ROOT / "output_data" / "shannon_radii_comparison.csv"

ROMAN_CN = {
    "I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6,
    "VII": 7, "VIII": 8, "IX": 9, "X": 10, "XI": 11, "XII": 12,
}


class TableParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.raw_rows: list[list[tuple[str, int]]] = []
        self._cells: list[tuple[str, int]] | None = None
        self._text: list[str] = []
        self._rowspan = 1

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self._cells = []
        elif tag == "td" and self._cells is not None:
            self._text = []
            self._rowspan = next(
                (int(value) for name, value in attrs if name.lower() == "rowspan"),
                1,
            )

    def handle_data(self, data):
        if self._cells is not None:
            self._text.append(data)

    def handle_endtag(self, tag):
        if tag == "td" and self._cells is not None:
            text = " ".join("".join(self._text).split())
            self._cells.append((text, self._rowspan))
            self._text = []
        elif tag == "tr" and self._cells is not None:
            if self._cells:
                self.raw_rows.append(self._cells)
            self._cells = None

    def expanded_rows(self) -> list[list[str]]:
        """Expand HTML rowspan cells into complete seven-column rows."""
        pending: dict[int, tuple[str, int]] = {}
        expanded = []
        for raw in self.raw_rows:
            row = []
            column = 0
            cell_index = 0
            while cell_index < len(raw) or pending:
                if column in pending:
                    text, remaining = pending[column]
                    row.append(text)
                    if remaining <= 1:
                        del pending[column]
                    else:
                        pending[column] = (text, remaining - 1)
                    column += 1
                    continue
                if cell_index >= len(raw):
                    break
                text, rowspan = raw[cell_index]
                row.append(text)
                if rowspan > 1:
                    pending[column] = (text, rowspan - 1)
                column += 1
                cell_index += 1
            expanded.append(row)
        return expanded


def cn_value(text: str) -> int | None:
    text = text.strip().upper()
    if text in ROMAN_CN:
        return ROMAN_CN[text]
    match = re.fullmatch(r"(?:CN)?\s*(\d+)", text)
    return int(match.group(1)) if match else None


def fetch_source_rows():
    html = urlopen(URL, timeout=30).read().decode("iso-8859-1")
    parser = TableParser()
    parser.feed(html)
    rows = []
    for row in parser.expanded_rows():
        if len(row) != 7 or row[0] == "Ion":
            continue
        ion, charge, coord, spin, crystal, ionic, key = row
        try:
            charge_value = int(charge)
            crystal_value = float(crystal)
            ionic_value = float(ionic)
        except ValueError:
            continue
        cn = cn_value(coord)
        if cn is None:
            continue
        rows.append({
            "element": ion,
            "charge": charge_value,
            "coordination_label": coord,
            "coordination_number": cn,
            "spin_state": spin,
            "crystal_radius_A": crystal_value,
            "ionic_radius_A": ionic_value,
            "key": key,
            "source": URL,
        })
    return rows


def load_local_table():
    """Shannon rows of the project table (first row per key, as the loader does),
    plus the rows that come from other sources."""
    with LOCAL_TABLE.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    rows.sort(key=lambda row: (row["element"], int(row["charge"]),
                               int(row["coordination_number"]),
                               row.get("spin_state") != "High Spin"))
    shannon, other = {}, []
    for row in rows:
        if row["source"] != URL:
            other.append(row)
            continue
        key = (row["element"], int(row["charge"]), int(row["coordination_number"]))
        shannon.setdefault(key, float(row["ionic_radius_A"]))
    return shannon, other


def compare(source_rows, local):
    source_map = {}
    for row in source_rows:
        key = (row["element"], row["charge"], row["coordination_number"])
        source_map[key] = row["ionic_radius_A"]
    local_map = dict(local)
    keys = sorted(set(source_map) | set(local_map))
    rows = []
    for key in keys:
        source_value = source_map.get(key)
        local_value = local_map.get(key)
        if source_value is None:
            status = "missing_from_source"
        elif local_value is None:
            status = "missing_from_local"
        elif abs(source_value - local_value) <= 1e-9:
            status = "match"
        else:
            status = "different"
        rows.append({
            "element": key[0],
            "charge": key[1],
            "coordination_number": key[2],
            "source_ionic_radius_A": "" if source_value is None else source_value,
            "local_ionic_radius_A": "" if local_value is None else local_value,
            "difference_A": "" if source_value is None or local_value is None else local_value - source_value,
            "status": status,
        })
    return rows


def main():
    source_rows = fetch_source_rows()
    local, other = load_local_table()
    comparison = compare(source_rows, local)
    SOURCE_OUT.parent.mkdir(parents=True, exist_ok=True)
    DIFF_OUT.parent.mkdir(parents=True, exist_ok=True)
    with SOURCE_OUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(source_rows[0]))
        writer.writeheader()
        writer.writerows(source_rows)
    with DIFF_OUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(comparison[0]))
        writer.writeheader()
        writer.writerows(comparison)
    counts = {}
    for row in comparison:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    print(f"Downloaded source rows: {len(source_rows)}")
    print(f"Shannon rows in {LOCAL_TABLE.name}: {len(local)}")
    print(f"Union keys compared: {len(comparison)}")
    print("Comparison counts:", counts)
    print(f"Rows from other sources, not compared: {len(other)}")
    for row in other:
        print(f"  {row['element']}{row['charge']:+} CN {row['coordination_number']}: "
              f"{row['ionic_radius_A']} A  ({row['source']})")
    print(f"Wrote {SOURCE_OUT}")
    print(f"Wrote {DIFF_OUT}")


if __name__ == "__main__":
    main()
