"""Generate LITmp_AlkPnX.csv — the canonical reference compound set for
synthbench v0.3, drawn from Materials Project with explicit selection criteria.

Inputs:
    07_data/source_data/mp_with_icsd_labels.parquet  (MP snapshot 2026-01-10)
Outputs:
    data/LITmp_AlkPnX.csv

Selection criteria:
    1. nelements == 3 (ternary)
    2. icsd_positive_any == True (present in ICSD per MP's database_IDs)
    3. A-site in {Li, Na, K, Rb, Cs}
    4. B-site in {Pb, Sn, Bi, Sb, In}
    5. X-site in {F, Cl, Br, I}
    6. Charge-balanceable with A=+1, X=-1, and B in the common oxidation
       states for that element. Compounds requiring B oxidation states
       outside the common set are rejected.

This pool is the R2/R3 reference for both the 41-compound retrospective
and the MP-scale validation. Replaces the curated LIT78 from v0.2.x.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from collections import Counter
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]

import pandas as pd

ALKALI = {"Li", "Na", "K", "Rb", "Cs"}
HALIDES = {"F", "Cl", "Br", "I"}
B_OX_OPTIONS = {
    "Pb": [2, 4], "Sn": [2, 4], "Bi": [3, 5], "Sb": [3, 5], "In": [1, 3],
}

_FMTOK = re.compile(r"([A-Z][a-z]?|\d+|\(|\))")


def parse_formula(f: str) -> Counter:
    tokens = _FMTOK.findall(f)
    stack: list = [Counter()]
    i = 0
    while i < len(tokens):
        t = tokens[i]
        if t == "(":
            stack.append(Counter()); i += 1
        elif t == ")":
            grp = stack.pop(); mult = 1
            if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                mult = int(tokens[i + 1]); i += 2
            else: i += 1
            for el, n in grp.items(): stack[-1][el] += n * mult
        elif t and t[0].isalpha():
            elem = t; mult = 1
            if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                mult = int(tokens[i + 1]); i += 2
            else: i += 1
            stack[-1][elem] += mult
        else: i += 1
    return stack[0]


def in_pool(row) -> bool:
    e = set(row["elements"])
    return (row["nelements"] == 3 and row["icsd_positive_any"]
            and bool(ALKALI & e)
            and bool(B_OX_OPTIONS.keys() & e)
            and bool(HALIDES & e))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mp-snapshot", required=True,
                        help="Path to mp_with_icsd_labels.parquet")
    parser.add_argument("--out", default=str(PROJECT_ROOT / "data" / "LITmp_AlkPnX.csv"))
    args = parser.parse_args()

    df = pd.read_parquet(args.mp_snapshot)
    mask = df.apply(in_pool, axis=1)
    sub = df[mask].reset_index(drop=True)
    print(f"Candidate pool size: {len(sub)}")

    refs, rejected = [], []
    for _, row in sub.iterrows():
        formula = row["formula_pretty"]
        counts = parse_formula(formula)
        elems = list(row["elements"])
        a_sym = next((e for e in elems if e in ALKALI), None)
        b_sym = next((e for e in elems if e in B_OX_OPTIONS), None)
        x_sym = next((e for e in elems if e in HALIDES), None)
        if not (a_sym and b_sym and x_sym):
            rejected.append((formula, "missing site")); continue
        a_n, b_n, x_n = counts[a_sym], counts[b_sym], counts[x_sym]
        g = math.gcd(math.gcd(a_n, b_n), x_n)
        if g > 1: a_n //= g; b_n //= g; x_n //= g
        required = x_n - a_n
        if required % b_n != 0:
            rejected.append((formula, f"non-integer B")); continue
        b_ox = required // b_n
        if b_ox not in B_OX_OPTIONS[b_sym]:
            rejected.append((formula, f"B={b_ox} infeasible")); continue
        refs.append({
            "formula": formula, "A": a_sym, "B": b_sym, "X": x_sym,
            "stoich": [a_n, b_n, x_n], "B_ox": int(b_ox),
            "mp_ids": list(row["material_ids"]),
            "icsd_ids": list(row["icsd_ids_all"]),
            "n_polymorphs": int(row["n_polymorphs"]),
            "e_hull": float(row["energy_above_hull_min"]),
        })
    print(f"Accepted: {len(refs)}   Rejected: {len(rejected)}")
    for f, reason in rejected:
        print(f"  rejected {f}: {reason}")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["# LITmp_AlkPnX — alkali-pnictide-halide ICSD-positive ternaries"])
        w.writerow(["# Generated from MP snapshot 2026-01-10"])
        w.writerow(["# See build_LITmp_AlkPnX.py docstring for selection criteria"])
        w.writerow([f"# Pool size: {len(refs)} compounds"])
        w.writerow(["#"])
        w.writerow(["formula", "A_site", "B_site", "X_site",
                    "stoich_A", "stoich_B", "stoich_X",
                    "ox_A", "ox_B", "ox_X",
                    "mp_ids", "icsd_ids", "n_polymorphs", "e_hull_min_eV"])
        for r in refs:
            w.writerow([r["formula"], r["A"], r["B"], r["X"],
                        r["stoich"][0], r["stoich"][1], r["stoich"][2],
                        1, r["B_ox"], -1,
                        ";".join(r["mp_ids"]), ";".join(r["icsd_ids"]),
                        r["n_polymorphs"], f"{r['e_hull']:.4f}"])
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
