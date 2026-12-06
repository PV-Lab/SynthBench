#!/usr/bin/env python3
"""Strategies 4 and 5 of the grouping-strategy study, with reference recording.

Candidates: data/extended_ternaries.csv (15,335 compounds). References: its
ICSD-positive compounds; R2/R3 use those with a polymorph JSON (coordination
numbers), R1 uses all of them. Both strategies use compound-to-compound
matching and the shared-element rule (synthbench/filters/compound_match.py):

  s4_classes      chemistry classes, site roles, strict anion/B-charge regime
  s5_no_grouping  one pool, sorted stoichiometry, elements paired by count

Writes, per strategy, <out>/<strategy>/per_row.csv and passing_refs.parquet.

Usage:
    python analysis_scripts/run_grouping_strategies.py --out-dir output_data/grouping_strategies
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

from synthbench.filters.compound_match import Compound, Matcher, Slot, r1_match  # noqa: E402

ROLES = {"ABX": ("A", "B", "X"), "MXX": ("M", "X1", "X2")}
STRATEGIES = {"s4_classes": "classes", "s5_no_grouping": "none"}


def load_compounds(path):
    df = pd.read_csv(path)
    comps = {}
    for r in df.itertuples(index=False):
        roles = ROLES[r.model]
        slots = [Slot(role, getattr(r, f"site_{i}"), int(getattr(r, f"n_{i}")), int(getattr(r, f"ox_{i}")))
                 for i, role in enumerate(roles, 1)]
        comps[r.formula] = Compound(r.formula, r.model, r.chem_class, slots)
    return df, comps


def attach_cns(df, comps, json_dir):
    pretty = dict(zip(df.formula_pretty, df.formula))
    n = 0
    for p in df.loc[df.icsd_positive == 1, "formula_pretty"]:
        path = Path(json_dir) / f"{p}.json"
        if not path.exists():
            continue
        record = json.loads(path.read_text(encoding="utf-8"))
        variants = []
        for poly in record.get("polymorphs", []):
            eff = poly.get("coordination", {}).get("effective", {}).get("coordination", {})
            cns = {e["element"]: int(e["cn"]) for e in eff.values()
                   if e and e.get("element") and e.get("cn") is not None}
            variants.append(cns or None)
        comps[pretty[p]].cn_variants = variants or [None]
        n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default=str(ROOT / "data" / "extended_ternaries.csv"))
    ap.add_argument("--json-dir", default=str(ROOT / "data" / "icsd_polymorph_reference_json_v2"))
    ap.add_argument("--out-dir", default=str(ROOT / "output_data" / "grouping_strategies"))
    ap.add_argument("--hr", type=float, default=10.0)
    ap.add_argument("--max-rows", type=int, default=None)
    a = ap.parse_args()

    t0 = time.time()
    df, comps = load_compounds(a.candidates)
    n_json = attach_cns(df, comps, a.json_dir)
    pos = df[df.icsd_positive == 1]
    refs = [comps[f] for f, p in zip(pos.formula, pos.formula_pretty)
            if comps[f].cn_variants is not None]
    print(f"{len(df)} candidates; {len(pos)} ICSD-positive; {n_json} with polymorph JSON "
          f"used as R2/R3 references ({time.time() - t0:.0f}s)", flush=True)
    cls_of = dict(zip(df.formula, df.chem_class))
    cands = df if a.max_rows is None else df.head(a.max_rows)

    for name, grouping in STRATEGIES.items():
        t1 = time.time()
        holders = defaultdict(lambda: defaultdict(list))
        for f in pos.formula:
            c = comps[f]
            pool = c.chem_class if grouping == "classes" else "all"
            holders[pool][tuple(sorted(s.count for s in c.slots))].append((f, c.elset))
        matcher = Matcher(refs, grouping)
        rows, passing = [], []
        for i, r in enumerate(cands.itertuples(index=False), 1):
            c = comps[r.formula]
            r1, n_r1 = r1_match(c, holders, grouping)
            rec = {"formula": r.formula, "formula_pretty": r.formula_pretty, "group": r.group,
                   "chem_class": r.chem_class, "icsd_positive": r.icsd_positive,
                   "energy_above_hull": r.energy_above_hull, "pass_R1": int(r1), "n_R1_refs": n_r1}
            res = {}
            for fid in ("R2", "R3"):
                m = matcher.match(c, fid, a.hr)
                res[fid] = m.passed
                rec[f"pass_{fid}"] = "" if m.passed is None else int(m.passed)
                rec[f"{fid}_closest"] = m.closest or ""
                rec[f"{fid}_closest_pct"] = "" if m.closest_score is None else round(m.closest_score, 3)
                rec[f"{fid}_n_compared"] = m.n_compared
                rec[f"{fid}_n_passing"] = len(m.passing)
                for ref, score in m.passing:
                    passing.append((r.formula, fid, ref, round(score, 3), cls_of[ref]))
            rec["pass_R1R2R3"] = "" if None in (res["R2"], res["R3"]) else int(r1 and res["R2"] and res["R3"])
            rows.append(rec)
            if i % 5000 == 0:
                print(f"  {name}: {i}/{len(cands)} ({time.time() - t1:.0f}s)", flush=True)
        out = Path(a.out_dir) / name
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(out / "per_row.csv", index=False)
        pdf = pd.DataFrame(passing, columns=["candidate", "filter", "reference", "worst_site_pct",
                                             "reference_class"])
        pdf["candidate_class"] = pdf["candidate"].map(cls_of)
        pdf.to_parquet(out / "passing_refs.parquet", index=False)
        print(f"{name}: wrote {out} ({len(pdf):,} passing pairs) in {time.time() - t1:.0f}s", flush=True)


if __name__ == "__main__":
    main()
