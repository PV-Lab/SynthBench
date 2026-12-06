#!/usr/bin/env python3
"""Strategies 4 and 5 with positional matching and reference-derived CNs.

Rules: synthbench/filters/positional_match.py. Candidates and references come
from data/extended_ternaries.csv (15,335 compounds; references are its
ICSD-positive compounds). Element order is pymatgen's reduced formula
(formula_pretty); counts and charges per element come from the list.
Polymorph CNs come from the ICSD polymorph JSONs (by element).

  s4_classes      pool = the candidate's chemistry class
  s5_no_grouping  pool = all ICSD compounds

Writes <out>/<strategy>/per_row.csv and passing_refs.parquet.

Usage:
    python analysis_scripts/run_positional_strategies.py \
        --out-dir output_data/grouping_strategies_positional
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from synthbench.filters.positional_match import PCompound, PositionalMatcher, r1  # noqa: E402
from synthbench.reference_composition import normalize_ternary  # noqa: E402

STRATEGIES = {"s4_classes": False, "s5_no_grouping": True}


def load(path, json_dir):
    df = pd.read_csv(path)
    comps = {}
    for r in df.itertuples(index=False):
        elements = normalize_ternary(r.formula_pretty).elements      # pymatgen order
        info = {getattr(r, f"site_{i}"): (int(getattr(r, f"n_{i}")), int(getattr(r, f"ox_{i}")))
                for i in (1, 2, 3)}
        comps[r.formula_pretty] = PCompound(
            r.formula_pretty, r.chem_class, tuple(elements),
            tuple(info[e][0] for e in elements), tuple(info[e][1] for e in elements))
    n_json = 0
    for p in df.loc[df.icsd_positive == 1, "formula_pretty"]:
        path_j = Path(json_dir) / f"{p}.json"
        if not path_j.exists():
            continue
        rec = json.loads(path_j.read_text(encoding="utf-8"))
        for poly in rec.get("polymorphs", []):
            eff = poly.get("coordination", {}).get("effective", {}).get("coordination", {})
            cns = {e["element"]: int(e["cn"]) for e in eff.values()
                   if e and e.get("element") and e.get("cn") is not None}
            comps[p].cn_variants.append(cns or None)
        n_json += 1
    return df, comps, n_json


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default=str(ROOT / "data" / "extended_ternaries.csv"))
    ap.add_argument("--json-dir", default=str(ROOT / "data" / "icsd_polymorph_reference_json_v2"))
    ap.add_argument("--out-dir", default=str(ROOT / "output_data" / "grouping_strategies_positional"))
    ap.add_argument("--hr", type=float, default=10.0)
    ap.add_argument("--max-rows", type=int, default=None)
    a = ap.parse_args()

    t0 = time.time()
    df, comps, n_json = load(a.candidates, a.json_dir)
    pos = df[df.icsd_positive == 1]
    refs = [comps[p] for p in pos.formula_pretty]
    n_poly = sum(len(c.cn_variants) for c in refs)
    print(f"{len(df)} candidates; {len(refs)} ICSD references; {n_json} with polymorph JSON "
          f"({n_poly} polymorphs) ({time.time() - t0:.0f}s)", flush=True)
    cls_of = dict(zip(df.formula_pretty, df.chem_class))
    cands = df if a.max_rows is None else df.head(a.max_rows)

    for name, pooled in STRATEGIES.items():
        t1 = time.time()
        holders = defaultdict(list)
        for c in refs:
            holders[("all" if pooled else c.chem_class, c.counts)].append(c.formula)
        matcher = PositionalMatcher(refs, pooled)
        rows, passing = [], []
        for r in cands.itertuples(index=False):
            c = comps[r.formula_pretty]
            ok1, n1 = r1(c, holders, pooled)
            rec = {"formula_pretty": c.formula, "formula": r.formula, "group": r.group,
                   "chem_class": c.chem_class, "icsd_positive": r.icsd_positive,
                   "energy_above_hull": r.energy_above_hull,
                   "elements": "-".join(c.elements), "counts": "-".join(map(str, c.counts)),
                   "charges": "/".join(f"{q:+d}" for q in c.charges),
                   "pass_R1": int(ok1), "n_R1_refs": n1}
            res = {}
            for fid, fn in (("R2", matcher.r2), ("R3", matcher.r3)):
                m = fn(c, a.hr)
                res[fid] = m.passed
                rec[f"pass_{fid}"] = "" if m.passed is None else int(m.passed)
                rec[f"{fid}_closest"] = m.closest or ""
                rec[f"{fid}_closest_pct"] = "" if m.closest_score is None else round(m.closest_score, 3)
                rec[f"{fid}_n_compared"] = m.n_compared
                rec[f"{fid}_n_passing"] = len(m.passing)
                for ref, score in m.passing:
                    passing.append((c.formula, fid, ref, round(score, 3), cls_of[ref]))
            rec["pass_R1R2R3"] = "" if None in (res["R2"], res["R3"]) else int(ok1 and res["R2"] and res["R3"])
            rows.append(rec)
        out = Path(a.out_dir) / name
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(out / "per_row.csv", index=False)
        pdf = pd.DataFrame(passing, columns=["candidate", "filter", "reference", "worst_site_pct",
                                             "reference_class"])
        pdf["candidate_class"] = pdf["candidate"].map(cls_of)
        pdf.to_parquet(out / "passing_refs.parquet", index=False)
        print(f"{name}: {len(rows)} compounds, {len(pdf):,} passing pairs, {time.time() - t1:.0f}s",
              flush=True)


if __name__ == "__main__":
    main()
