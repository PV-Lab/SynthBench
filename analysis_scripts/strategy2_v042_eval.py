#!/usr/bin/env python3
"""Strategy 2: the v0.4.2 MP-scale evaluation, instrumented to record references.

Runs on v0.4.2's own code (imported from --v042-root, read-only): its
element-presence chemistry classes, oxidation-state cache, polymorph JSON
references, Shannon lookup, A/B/X site assignment, strict regime and per-site
"any reference" rule. Two rules are added on request:

  * R1 leave-one-out (v0.4.2 had none for R1);
  * shared-element rule for R1, R2 and R3: a reference counts only if it shares
    at most two elements with the candidate (a reference with the candidate's
    own element set is excluded, which also covers the candidate's own formula).

--baseline-mode switches both off (R2/R3 keep v0.4.2's formula leave-one-out),
so the output can be checked row for row against v0.4.2's own run.

Per compound and filter the script records, per A/B/X site, the closest
reference and its % difference, and every reference within HR% (long table).

Usage:
    python analysis_scripts/strategy2_v042_eval.py --v042-root PATH --out-dir DIR \
        --ox-cache FILE [--baseline-mode] [--hr 10]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from collections import defaultdict
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v042-root", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--ox-cache", required=True, type=Path,
                    help="copy of v0.4.2's ox_cache.json (read and updated in place)")
    ap.add_argument("--hr", type=float, default=10.0)
    ap.add_argument("--baseline-mode", action="store_true")
    a = ap.parse_args()

    root = a.v042_root.resolve()
    sys.path.insert(0, str(root))
    import pandas as pd
    import run_mp_scale as v  # v0.4.2 runner (module-level helpers only)
    from synthbench.filters import base as B
    from synthbench.filters.base import assign_sites, parse_formula
    from synthbench.filters.data_tables import pauling_en, shannon_radius
    assert Path(B.__file__).resolve().is_relative_to(root), "imported the wrong synthbench"

    B.MATCH_MODE, B.LOOSE_MATCH = "any", False
    hr = a.hr
    sites3 = ("A", "B", "X")

    def elset(formula):
        return frozenset(sym for sym, _ in parse_formula(formula))

    t0 = time.time()
    v.load_ox_cache(str(a.ox_cache))
    tern = v.load_ternaries(str(root / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet"),
                            None, cache_path=str(a.ox_cache))
    refs = v.load_json_ternaries(str(root / "data" / "icsd_polymorph_reference_json_v2"))
    pools = v.build_class_references(refs)

    # R1 reference with formulas, from the same CSV v0.4.2 uses by default.
    r1_holders = defaultdict(lambda: defaultdict(list))
    with open(root / "data" / "class_stoich_reference_formula_order.csv", newline="",
              encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            counts = [row.get("stoich_n1", row.get("stoich_A")), row.get("stoich_n2", row.get("stoich_B")),
                      row.get("stoich_n3", row.get("stoich_C"))]
            key = tuple(sorted(int(c) for c in counts))
            for f in filter(None, (row.get("representative_formulas") or "").split(";")):
                r1_holders[row["chem_class"]][key].append((f, elset(f)))

    # Index reference polymorphs by (class, stoichiometry vector); precompute their sites.
    ref_sites, index = {}, defaultdict(list)
    for cls, lst in pools.items():
        for r in lst:
            if r.formula not in ref_sites:
                try:
                    ref_sites[r.formula] = assign_sites(r.formula)
                except Exception:
                    ref_sites[r.formula] = None
            index[(cls, tuple(r.stoichiometry))].append(r)
    print(f"  loaded {len(tern)} candidates, {sum(map(len, pools.values()))} reference polymorphs "
          f"({time.time() - t0:.0f}s)", flush=True)

    per_row, passing = [], []

    def run_filter(fid, t, comp, ox, csites, refs_here):
        """Replicates v0.4.2 r2_ionic_radii / r3_electronegativity; returns (passed, detail)."""
        detail = {s: (None, None) for s in sites3}
        if ox.get("B") is not None and ox["B"] <= 0:
            return False, detail, "B-site not a cation"
        cand = {}
        for s in sites3:
            sym = csites[s][0]
            try:
                cand[s] = (shannon_radius(sym, ox[s], {"A": 12, "B": 6, "X": 6}[s]) if fid == "R2"
                           else pauling_en(sym))
            except KeyError:
                return False, detail, f"missing value for {s}"
        values = {s: [] for s in sites3}
        for r in refs_here:
            rs = ref_sites.get(r.formula)
            if rs is None:
                continue
            if rs["X"][0] != csites["X"][0] or r.oxidation_states.get("B") != ox["B"]:
                continue
            for s in sites3:
                sym = rs[s][0]
                if fid == "R2":
                    o = r.oxidation_states.get(s)
                    if o is None:
                        continue
                    cn = (r.coordination_numbers or {}).get(s)
                    try:
                        val = shannon_radius(sym, o, cn)
                    except KeyError:
                        continue
                else:
                    try:
                        val = pauling_en(sym)
                    except KeyError:
                        continue
                values[s].append((val, r.formula))
        if not any(values[s] for s in sites3):
            return False, detail, "no compatible references"
        ok_all = True
        for s in sites3:
            diffs = [(abs(cand[s] - val) / abs(val) * 100.0, f) for val, f in values[s] if val != 0]
            if not diffs:
                ok_all = False
                continue
            best = min(diffs)
            detail[s] = (best[1], best[0])
            ok_all &= best[0] <= hr
            seen = {}
            for d, f in diffs:
                if d <= hr and d < seen.get(f, float("inf")):
                    seen[f] = d
            for f, d in seen.items():
                passing.append((t["composition"], fid, s, f, round(d, 4)))
        return ok_all, detail, ""

    for i, t in enumerate(tern):
        if i % 10000 == 0 and i:
            print(f"    ...{i}/{len(tern)} ({time.time() - t0:.0f}s)", flush=True)
        comp, ox, cls = t["composition"], t["ox"], t["chem_class"]
        own = elset(comp)
        key = tuple(sorted(t["stoich"]))
        holders = r1_holders.get(cls, {}).get(key, [])
        if a.baseline_mode:
            r1 = bool(holders) or key in {k for k in r1_holders.get(cls, {})}
            r1_n = len(holders)
        else:
            usable = [f for f, es in holders if es != own]
            r1, r1_n = bool(usable), len(usable)
        rec = {"composition": comp, "chem_class_v042": cls, "icsd_positive": int(t["icsd"]),
               "energy_above_hull": t["ehull"], "ox_A": "", "ox_B": "", "ox_X": "",
               "pass_R1": int(r1), "n_R1_refs": r1_n}
        r2 = r3 = None
        if ox is not None:
            rec.update(ox_A=ox["A"], ox_B=ox["B"], ox_X=ox["X"])
            refs_here = index.get((cls, tuple(t["stoich"])), [])
            if a.baseline_mode:
                refs_here = [r for r in refs_here if r.formula != comp]
            else:
                refs_here = [r for r in refs_here if elset(r.formula) != own]
            rec["n_refs_compared"] = len({r.formula for r in refs_here})
            try:
                csites = assign_sites(comp)
            except ValueError:
                csites = None
            for fid in ("R2", "R3"):
                if csites is None:
                    res, det, why = False, {s: (None, None) for s in sites3}, "invalid composition"
                else:
                    try:
                        res, det, why = run_filter(fid, t, comp, ox, csites, refs_here)
                    except Exception as exc:
                        res, det, why = None, {s: (None, None) for s in sites3}, f"error: {exc}"
                if fid == "R2":
                    r2 = res
                else:
                    r3 = res
                for s in sites3:
                    rec[f"{fid}_{s}_closest"] = det[s][0] or ""
                    rec[f"{fid}_{s}_diff"] = "" if det[s][1] is None else round(det[s][1], 3)
                rec[f"{fid}_note"] = why
        rec["pass_R2"] = "" if r2 is None else int(r2)
        rec["pass_R3"] = "" if r3 is None else int(r3)
        rec["pass_R1R2R3"] = "" if None in (r2, r3) else int(r1 and r2 and r3)
        per_row.append(rec)

    a.out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(per_row).to_csv(a.out_dir / "strategy2_per_row.csv", index=False)
    pd.DataFrame(passing, columns=["candidate", "filter", "site", "reference", "pct_diff"]) \
        .to_parquet(a.out_dir / "strategy2_passing_refs.parquet", index=False)
    v.save_ox_cache(str(a.ox_cache))
    print(f"Wrote {a.out_dir / 'strategy2_per_row.csv'} and strategy2_passing_refs.parquet "
          f"({len(passing):,} site-level matches) in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
