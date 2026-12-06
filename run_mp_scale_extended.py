#!/usr/bin/env python3
"""run_mp_scale_extended.py - R1-R3 on the extended ternary list (groups clean, A, B, C).

Companion to run_mp_scale.py --candidates. Candidates, oxidation states, classes
and site roles all come from data/extended_ternaries.csv
(analysis_scripts/build_extended_ternary_list.py); R2/R3 use the site-role
filters in synthbench/filters/site_based.py so ABX compounds without an
A-site-list cation and mixed-anion (M, X1, X2) compounds are handled by the same
rules.

METHODOLOGY (identical to the clean run except where noted):
  * Leave-one-out on every reference-based filter: the candidate's own formula
    is excluded from its R1 stoichiometry reference and its R2/R3 references.
  * R1: class-specific sorted stoichiometry keys of ICSD-positive formulas in the
    loaded groups.
  * R2/R3 references: ICSD-positive formulas in the loaded groups that have a
    polymorph JSON; polymorph CNs are mapped to site roles by element.
    Candidates use the default CNs (A 12, B 6, X 6; M/X1/X2 6).
  * Group C (an anion with no Shannon radius): R2 is not evaluated, so R1nR2nR3 is
    undefined; R1 and R3 are reported.

Run with --groups clean to check this runner against run_mp_scale.py --candidates
on the clean list (the per-row results must be identical).

Usage:
    python run_mp_scale_extended.py
    python run_mp_scale_extended.py --groups clean --out-dir output_data/extended_check_clean
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from run_mp_scale import make_result_dir, _i  # noqa: E402
from synthbench.filters import base as _fbase  # noqa: E402
from synthbench.filters.site_based import ROLES, SiteCompound, r2_sites, r3_sites  # noqa: E402


def load_candidates(path, groups, max_rows=None):
    out = []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["group"] not in groups:
                continue
            roles = ROLES[row["model"]]
            compound = SiteCompound(
                formula=row["formula"], model=row["model"],
                sites={r: row[f"site_{i}"] for i, r in enumerate(roles, 1)},
                counts={r: int(row[f"n_{i}"]) for i, r in enumerate(roles, 1)},
                ox={r: int(row[f"ox_{i}"]) for i, r in enumerate(roles, 1)})
            out.append({
                "c": compound, "formula_pretty": row["formula_pretty"], "group": row["group"],
                "chem_class": row["chem_class"], "r2_evaluable": row["r2_evaluable"] == "1",
                "icsd": row["icsd_positive"] == "1",
                "ehull": float(row["energy_above_hull"]) if row["energy_above_hull"] else None,
                "R1": None, "R2": None, "R3": None, "R123": None,
            })
            if max_rows is not None and len(out) >= max_rows:
                break
    print(f"  [load] {len(out)} candidates from {path} (groups {','.join(sorted(groups))})",
          flush=True)
    return out


def load_references(rows, json_dir):
    """One SiteCompound per polymorph of every ICSD-positive row with a JSON record."""
    by_pretty = {t["formula_pretty"]: t for t in rows if t["icsd"]}
    refs, n_with_json = defaultdict(list), 0
    for path in sorted(Path(json_dir).glob("*.json")):
        t = by_pretty.get(path.stem)
        if t is None:
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        c = t["c"]
        role_of = {el: role for role, el in c.sites.items()}
        variants = []
        for polymorph in record.get("polymorphs", []):
            effective = (polymorph.get("coordination", {}).get("effective", {})
                         .get("coordination", {}))
            cns = {}
            for entry in effective.values():
                role = role_of.get((entry or {}).get("element"))
                if role and entry.get("cn") is not None:
                    try:
                        cns[role] = int(entry["cn"])
                    except (TypeError, ValueError):
                        pass
            variants.append(cns or None)
        for cns in variants or [None]:
            refs[t["pool"]].append(SiteCompound(c.formula, c.model, c.sites, c.counts, c.ox, cns))
        n_with_json += 1
    print(f"  [load] {n_with_json} of {len(by_pretty)} ICSD-positive formulas have polymorph "
          f"JSONs and are used as R2/R3 references", flush=True)
    return refs


def to_unordered(t, cn_variants=None):
    from synthbench.filters.unordered import Ion, UnorderedCompound
    c = t["c"]
    return UnorderedCompound(
        c.formula, [Ion(c.sites[r], c.counts[r], c.ox[r]) for r in c.roles],
        cn_variants or [None])


def load_unordered_references(rows, json_dir):
    """ICSD-positive rows with a polymorph JSON; one CN map (element -> CN) per polymorph."""
    by_pretty = {t["formula_pretty"]: t for t in rows if t["icsd"]}
    refs = []
    for path in sorted(Path(json_dir).glob("*.json")):
        t = by_pretty.get(path.stem)
        if t is None:
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        variants = []
        for polymorph in record.get("polymorphs", []):
            effective = (polymorph.get("coordination", {}).get("effective", {})
                         .get("coordination", {}))
            cns = {}
            for entry in effective.values():
                el = (entry or {}).get("element")
                if el and entry.get("cn") is not None:
                    try:
                        cns[el] = int(entry["cn"])
                    except (TypeError, ValueError):
                        pass
            variants.append(cns or None)
        refs.append(to_unordered(t, variants))
    print(f"  [load] {len(refs)} of {len(by_pretty)} ICSD-positive formulas have polymorph JSONs "
          f"and are used as order-free R2/R3 references", flush=True)
    return refs


def evaluate_unordered(rows, index, r1ref, hr, loo=True):
    t0 = time.time()
    for i, t in enumerate(rows):
        if i % 5000 == 0 and i:
            print(f"    ...{i}/{len(rows)} ({time.time() - t0:.0f}s)", flush=True)
        u = to_unordered(t)
        own = u.formula if loo else None
        holders = r1ref.get(t["pool"], {}).get(u.key, set())
        t["R1"] = bool(holders - {u.formula}) if loo else bool(holders)
        t["R2"] = index.r2(u, hr, own)
        t["R3"] = index.r3(u, hr, own)
        t["R123"] = None if None in (t["R1"], t["R2"], t["R3"]) else (t["R1"] and t["R2"] and t["R3"])


def r1_reference(rows):
    refs = defaultdict(lambda: defaultdict(set))
    for t in rows:
        if t["icsd"]:
            c = t["c"]
            refs[t["pool"]][tuple(sorted(c.counts.values()))].add(c.formula)
    return refs


def _stoich_key(c):
    return (c.model, tuple(c.counts[r] for r in c.roles))


def index_pools(pools):
    """{pool: {(model, site-ordered counts): [refs]}}. R2/R3 only ever compare
    references with the candidate's model and site-ordered stoichiometry, so
    pre-grouping by that key gives identical results with far fewer checks."""
    return {p: _group(refs) for p, refs in pools.items()}


def _group(refs):
    out = defaultdict(list)
    for r in refs:
        out[_stoich_key(r)].append(r)
    return out


def evaluate(rows, pools, r1ref, hr, loo=True):
    t0 = time.time()
    indexed = index_pools(pools)
    for i, t in enumerate(rows):
        if i % 5000 == 0 and i:
            print(f"    ...{i}/{len(rows)} ({time.time() - t0:.0f}s)", flush=True)
        c = t["c"]
        holders = r1ref.get(t["pool"], {}).get(tuple(sorted(c.counts.values())), set())
        t["R1"] = bool(holders - {c.formula}) if loo else bool(holders)
        ref = indexed.get(t["pool"], {}).get(_stoich_key(c), [])
        if loo:
            ref = [r for r in ref if r.formula != c.formula]
        t["R2"] = bool(r2_sites(c, ref, hr).passed) if t["r2_evaluable"] else None
        t["R3"] = bool(r3_sites(c, ref, hr).passed)
        t["R123"] = None if None in (t["R1"], t["R2"], t["R3"]) else (t["R1"] and t["R2"] and t["R3"])


def summarise(rows, ehull=0.001):
    def line(label, sub):
        pos = [t for t in sub if t["icsd"]]
        base = len(pos) / max(len(sub), 1)
        parts = [f"  {label:<32} n={len(sub):5d} base={base:.3f}"]
        for fid in ("R1", "R2", "R3", "R123"):
            ev = [t for t in sub if t[fid] is not None]
            if not ev:
                parts.append(f"{fid}: n/a")
                continue
            kept = [t for t in ev if t[fid]]
            tp = sum(t["icsd"] for t in kept)
            prec = tp / len(kept) if kept else 0.0
            rec = tp / max(sum(t["icsd"] for t in ev), 1)
            parts.append(f"{fid}: P={prec:.3f} R={rec:.3f} EF={prec / base if base else 0:.2f}")
        return " | ".join(parts)
    print("\nPer group:")
    for g in ("clean", "A", "B", "C"):
        sub = [t for t in rows if t["group"] == g]
        if sub:
            print(line(f"group {g}", sub))
    print("\nPer class (groups A-C, new compounds only):")
    classes = sorted({(t["group"], t["chem_class"]) for t in rows if t["group"] != "clean"})
    for g, cls in classes:
        print(line(f"{g}: {cls}", [t for t in rows if t["group"] == g and t["chem_class"] == cls]))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default=str(HERE / "data" / "extended_ternaries.csv"))
    ap.add_argument("--groups", default="clean,A,B,C",
                    help="comma-separated groups to load as candidates and references")
    ap.add_argument("--json-dir", default=str(HERE / "data" / "icsd_polymorph_reference_json_v2"))
    ap.add_argument("--hr", type=float, default=10.0)
    ap.add_argument("--match", choices=["any", "mean"], default="any")
    ap.add_argument("--regime", choices=["strict", "loose"], default="strict")
    ap.add_argument("--max-rows", type=int, default=None)
    ap.add_argument("--out", default="mp_eval_per_row.csv")
    ap.add_argument("--out-dir", default="output_data/mp_scale_extended")
    ap.add_argument("--skip-figures", action="store_true",
                    help="skip the extended-class SI figure")
    ap.add_argument("--no-classes", action="store_true",
                    help="ignore chemistry classes: R1, R2 and R3 draw references from one pool "
                         "of all ICSD-positive compounds (combine with --regime loose to drop the "
                         "anion and B-charge restriction as well)")
    ap.add_argument("--unordered", action="store_true",
                    help="exploratory: match on sorted stoichiometry only, no classes, no site "
                         "roles, no anion/charge restriction; R2/R3 compare each candidate with "
                         "every same-stoichiometry reference (synthbench/filters/unordered.py)")
    args = ap.parse_args()
    if args.unordered:
        args.no_classes = True

    groups = {g.strip() for g in args.groups.split(",") if g.strip()}
    result_dir = make_result_dir(args.out_dir)
    out_csv = result_dir / Path(args.out).name
    print(f"Results directory: {result_dir}")
    _fbase.MATCH_MODE = args.match
    _fbase.LOOSE_MATCH = args.regime == "loose"
    print(f"R2/R3 site-matching rule: {args.match.upper()}  |  regime: {args.regime.upper()}  "
          f"|  HR={args.hr}%  |  leave-one-out on R1, R2, R3")

    rows = load_candidates(args.candidates, groups, args.max_rows)
    all_rows = rows if args.max_rows is None else load_candidates(args.candidates, groups)
    for t in {id(t): t for t in rows + all_rows}.values():
        t["pool"] = "all" if args.no_classes else t["chem_class"]
    print(f"Reference pools: {'one pool, no chemistry classes' if args.no_classes else 'per chemistry class'}")
    if args.unordered:
        from synthbench.filters.unordered import UnorderedIndex
        print("  mode: order-free, stoichiometry-only matching")
        index = UnorderedIndex(load_unordered_references(all_rows, args.json_dir))
        evaluate_unordered(rows, index, r1_reference(all_rows), args.hr)
    else:
        pools = load_references(all_rows, args.json_dir)
        print("  per-class R2/R3 reference polymorphs:", {k: len(v) for k, v in sorted(pools.items())})
        evaluate(rows, pools, r1_reference(all_rows), args.hr)
    summarise(rows)

    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["formula", "formula_pretty", "group", "model", "chem_class", "r2_evaluable",
                    "icsd_positive", "energy_above_hull", "site_1", "site_2", "site_3",
                    "ox_1", "ox_2", "ox_3", "pass_R1", "pass_R2", "pass_R3", "pass_R1R2R3"])
        for t in rows:
            c = t["c"]
            roles = c.roles
            w.writerow([c.formula, t["formula_pretty"], t["group"], c.model, t["chem_class"],
                        int(t["r2_evaluable"]), int(t["icsd"]), t["ehull"],
                        *[c.sites[r] for r in roles], *[c.ox[r] for r in roles],
                        _i(t["R1"]), _i(t["R2"]), _i(t["R3"]), _i(t["R123"])])
    print(f"\nWrote per-row evaluation table: {out_csv}")

    if not args.skip_figures:
        script = HERE / "analysis_scripts" / "fig_si_extended_classes.py"
        if script.exists():
            subprocess.run([sys.executable, str(script), str(out_csv.resolve()), str(result_dir)],
                           check=False)


if __name__ == "__main__":
    main()
