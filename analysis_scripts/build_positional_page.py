#!/usr/bin/env python3
"""Build the shareable page comparing strategies 4 and 5 (positional rules).

Inputs: output_data/grouping_strategies_positional/{s4_classes,s5_no_grouping}
(run_positional_strategies.py), data/extended_ternaries.csv, the polymorph JSONs,
the 41-compound experimental dataset, and the paper run's experimental CSV for
context. Evaluates the 41 experimental compounds with both strategies (same ICSD
reference pool, own formula left out), computes all metrics, and writes a single
self-contained HTML page (data embedded) plus the data as JSON.

Usage:
    python analysis_scripts/build_positional_page.py
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))

from run_positional_strategies import load  # noqa: E402
from synthbench.datasets import EXP41  # noqa: E402
from synthbench.filters.positional_match import PCompound, PositionalMatcher, r1  # noqa: E402

EHULL = 0.001
STRATS = {"s4": ("s4_classes", False), "s5": ("s5_no_grouping", True)}
CAP = "∩"


def sel_cols(t):
    r2 = pd.to_numeric(t["pass_R2"], errors="coerce")
    r3 = pd.to_numeric(t["pass_R3"], errors="coerce")
    r1_ = t["pass_R1"].astype(float)
    hull = (t["energy_above_hull"] <= EHULL).astype(float)
    def both(a, b):
        return pd.Series(np.where(a.notna() & b.notna(), ((a == 1) & (b == 1)).astype(float), np.nan), index=t.index)
    r23 = both(r2, r3)
    return {"R1": r1_, "R2": r2, "R3": r3, f"R2{CAP}R3": r23,
            f"R1{CAP}R2{CAP}R3": both(r1_, r23), "on-hull": hull,
            "on-hull + R3": both(hull, r3), f"on-hull + R2{CAP}R3": both(hull, r23)}


def metrics(sel, y, rng, n_boot=1000):
    d = sel.notna().to_numpy()
    s = (sel == 1).to_numpy()
    y = y.to_numpy().astype(bool)
    if not d.any() or not (s & d).any():
        return None
    def calc(ss, yy, dd):
        with np.errstate(invalid="ignore", divide="ignore"):
            tp = (ss & yy & dd).sum(-1); kept = (ss & dd).sum(-1); npos = (yy & dd).sum(-1)
            p = tp / kept
            return p, tp / npos, p / (npos / dd.sum(-1))
    p, r, e = calc(s, y, d)
    idx = rng.integers(0, len(y), size=(n_boot, len(y)))
    pb, _, eb = calc(s[idx], y[idx], d[idx])
    q = lambda a: [float(np.nanpercentile(a, 2.5)), float(np.nanpercentile(a, 97.5))]
    return dict(n=int(d.sum()), kept=int((s & d).sum()), prec=float(p), rec=float(r),
                f1=float(2 * p * r / (p + r)) if p + r else 0.0, enr=float(e),
                prec_ci=q(pb), enr_ci=q(eb), base=float(y[d].mean()))


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if hasattr(o, "item"):
        o = o.item()
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def experimental(comps, refs):
    """Evaluate the 41 experimental compounds: R1-R3 with both strategies, R4-R6 as in
    the original retrospective (fixed thresholds, no references; default CNs)."""
    from pymatgen.core import Composition
    from synthbench import r4_octahedral_factor, r5_goldschmidt, r6_bartel_tau
    from synthbench.datasets import candidate_oxidation_states
    from synthbench.reference_composition import normalize_ternary
    out = []
    matchers = {k: PositionalMatcher(refs, pooled) for k, (_, pooled) in STRATS.items()}
    holders = {k: defaultdict(list) for k in STRATS}
    for c in refs:
        holders["s4"][(c.chem_class, c.counts)].append(c.formula)
        holders["s5"][("all", c.counts)].append(c.formula)
    for row in EXP41:
        site_ox = candidate_oxidation_states(row)
        geo = {"R4": bool(r4_octahedral_factor(row.composition, 10.0, site_ox, None).passed),
               "R5": bool(r5_goldschmidt(row.composition, 10.0, site_ox, None).passed),
               "R6": bool(r6_bartel_tau(row.composition, 10.0, site_ox, None).passed)}
        comp = Composition(row.composition)
        f = comp.reduced_formula
        elements = normalize_ternary(f).elements
        amounts = comp.reduced_composition.get_el_amt_dict()
        guess = comp.oxi_state_guesses()
        ox = {el: int(v) for el, v in guess[0].items()} if guess else None
        c = PCompound(f, "halide", tuple(elements), tuple(int(amounts[e]) for e in elements),
                      tuple(ox[e] for e in elements))
        rec = {"f": f, "outcome": row.outcome, "y": int(row.is_success),
               "elements": list(elements), "counts": list(c.counts), "charges": list(c.charges),
               "geo": {k: int(v) for k, v in geo.items()}}
        for k, (_, pooled) in STRATS.items():
            ok1, n1 = r1(c, holders[k], pooled)
            res = {"r1": int(ok1), "n1": n1}
            for fid, fn in (("R2", matchers[k].r2), ("R3", matchers[k].r3)):
                m = fn(c, 10.0)
                res[fid] = {"p": None if m.passed is None else int(m.passed), "c": m.closest,
                            "s": m.closest_score, "n": m.n_compared, "k": len(m.passing),
                            "t": [[r_, round(s_, 2)] for r_, s_ in m.passing[:5]]}
            rec[k] = res
        out.append(rec)
    return out


def exp_metrics(rows, k="s4"):
    """Confusion counts for every selection, plus each selection's pass vector so the
    page can merge selections that agree on every compound (as in Figure 3)."""
    y = np.array([r["y"] for r in rows], bool)
    p = {"R1": np.array([r[k]["r1"] for r in rows], bool),
         "R2": np.array([bool(r[k]["R2"]["p"]) for r in rows]),
         "R3": np.array([bool(r[k]["R3"]["p"]) for r in rows])}
    for g in ("R4", "R5", "R6"):
        p[g] = np.array([bool(r["geo"][g]) for r in rows])
    sels = [("R1", p["R1"]), ("R2", p["R2"]), ("R3", p["R3"]), ("R4", p["R4"]), ("R5", p["R5"]),
            ("R6", p["R6"]), (f"R2{CAP}R3", p["R2"] & p["R3"]),
            (f"R1{CAP}R2{CAP}R3", p["R1"] & p["R2"] & p["R3"]),
            (f"R1{CAP}R2{CAP}R3{CAP}R4", p["R1"] & p["R2"] & p["R3"] & p["R4"]),
            (f"R1{CAP}R2{CAP}R3{CAP}R4{CAP}R5{CAP}R6",
             p["R1"] & p["R2"] & p["R3"] & p["R4"] & p["R5"] & p["R6"])]
    res = []
    for name, s in sels:
        tp, fp = int((s & y).sum()), int((s & ~y).sum())
        fn, tn = int((~s & y).sum()), int((~s & ~y).sum())
        pr = tp / (tp + fp) if tp + fp else None
        rc = tp / (tp + fn) if tp + fn else None
        res.append(dict(name=name, tp=tp, fp=fp, fn=fn, tn=tn, prec=pr, rec=rc,
                        f1=2 * pr * rc / (pr + rc) if pr and rc else 0.0,
                        vec="".join("1" if v else "0" for v in s)))
    return res


def paper_exp(path):
    """Original retrospective (LITmp reference, v0.4.2 rules) at HR = 10%, for context."""
    if not path.exists():
        return None
    d = pd.read_csv(path)
    y = d["is_success"] == 1
    out = {}
    for name, col in (("R1", "pass_R1"), ("R2", "pass_R2"), ("R3", "pass_R3"),
                      (f"R2{CAP}R3", "pass_R2R3"), (f"R1{CAP}R2{CAP}R3", "pass_R1R2R3")):
        s = d[col] == 1
        tp, fp, fn, tn = int((s & y).sum()), int((s & ~y).sum()), int((~s & y).sum()), int((~s & ~y).sum())
        p = tp / (tp + fp) if tp + fp else None
        r = tp / (tp + fn) if tp + fn else None
        out[name] = dict(tp=tp, fp=fp, fn=fn, tn=tn, prec=p, rec=r,
                         f1=2 * p * r / (p + r) if p and r else 0.0)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, default=ROOT / "output_data" / "grouping_strategies_positional")
    ap.add_argument("--paper-exp", type=Path, default=ROOT / "output_data" / "paper_figures_20261009"
                    / "work" / "exp41_LITmp" / "exp41_LITmp_LOO_HR10pct.csv")
    a = ap.parse_args()
    rng = np.random.default_rng(0)

    tabs = {k: pd.read_csv(a.dir / sub / "per_row.csv") for k, (sub, _) in STRATS.items()}
    tabs["s5"] = tabs["s5"].set_index("formula_pretty").loc[tabs["s4"].formula_pretty].reset_index()
    base = tabs["s4"]
    y = base["icsd_positive"] == 1
    sels = {k: sel_cols(t) for k, t in tabs.items()}

    order = ["R1", "R2", "R3", f"R2{CAP}R3", f"R1{CAP}R2{CAP}R3", "on-hull", "on-hull + R3",
             f"on-hull + R2{CAP}R3"]
    overall = {name: {k: metrics(sels[k][name], y, rng) for k in STRATS} for name in order}
    classes = base.groupby("chem_class").size().sort_values(ascending=False)
    per_class = {}
    for cls in classes.index:
        idx = base.index[base.chem_class == cls]
        per_class[cls] = {k: {name: metrics(sels[k][name].loc[idx], y.loc[idx], rng, 500)
                              for name in ("R2", "R3", "on-hull", "on-hull + R3")} for k in STRATS}

    # How strategy 5 differs from 4: compounds whose result changes, and cross-class support.
    diff = {}
    p5 = pd.read_parquet(a.dir / "s5_no_grouping" / "passing_refs.parquet")
    for fid in ("R2", "R3"):
        x4 = pd.to_numeric(tabs["s4"][f"pass_{fid}"], errors="coerce")
        x5 = pd.to_numeric(tabs["s5"][f"pass_{fid}"], errors="coerce")
        only5, only4 = (x4 == 0) & (x5 == 1), (x4 == 1) & (x5 == 0)
        q = p5[p5["filter"] == fid]
        same = q.reference_class == q.candidate_class
        g = q.assign(s=same).groupby("candidate").s.any()
        other_only = g.index[~g]
        diff[fid] = dict(only5=int(only5.sum()), only5_icsd=float(y[only5].mean()) if only5.any() else None,
                         only4=int(only4.sum()), cross_pairs=int((~same).sum()), pairs=int(len(q)),
                         other_only=int(len(other_only)),
                         other_only_icsd=float(base.set_index("formula_pretty").loc[other_only, "icsd_positive"].mean())
                         if len(other_only) else None)

    # Explorer data.
    passing = {k: pd.read_parquet(a.dir / sub / "passing_refs.parquet").sort_values("worst_site_pct")
               for k, (sub, _) in STRATS.items()}
    top = {k: {key: [[r, s] for r, s in zip(g.reference.head(5), g.worst_site_pct.head(5))]
               for key, g in pdf.groupby(["candidate", "filter"])} for k, pdf in passing.items()}
    explorer = []
    for i, r in base.iterrows():
        e = {"f": r.formula_pretty, "c": r.chem_class, "st": r.counts, "el": r.elements, "q": r.charges,
             "y": int(r.icsd_positive), "h": round(float(r.energy_above_hull), 4)}
        for k, t in tabs.items():
            q = t.loc[i]
            e[k] = {"r1": int(q.pass_R1), "n1": int(q.n_R1_refs)}
            for fid in ("R2", "R3"):
                p = pd.to_numeric(q[f"pass_{fid}"], errors="coerce")
                e[k][fid] = {"p": None if pd.isna(p) else int(p), "c": q[f"{fid}_closest"] if isinstance(q[f"{fid}_closest"], str) else None,
                             "s": None if pd.isna(pd.to_numeric(q[f"{fid}_closest_pct"], errors="coerce")) else float(q[f"{fid}_closest_pct"]),
                             "n": int(q[f"{fid}_n_compared"]), "k": int(q[f"{fid}_n_passing"]),
                             "t": top[k].get((r.formula_pretty, fid), [])}
        explorer.append(e)

    # Experimental retrospective with both strategies.
    df, comps, _ = load(ROOT / "data" / "extended_ternaries.csv", ROOT / "data" / "icsd_polymorph_reference_json_v2")
    refs = [comps[p] for p in df.loc[df.icsd_positive == 1, "formula_pretty"]]
    exp_rows = experimental(comps, refs)
    data = {"n": int(len(base)), "n_icsd": int(y.sum()), "overall": overall, "order": order,
            "classes": [[c, int(n), int(y[base.chem_class == c].sum())] for c, n in classes.items()],
            "per_class": per_class, "diff": diff, "explorer": explorer,
            "exp": {"rows": exp_rows, "metrics": exp_metrics(exp_rows), "paper": paper_exp(a.paper_exp)}}
    txt = json.dumps(clean(data), separators=(",", ":"), allow_nan=False)
    out = a.dir / "page"
    out.mkdir(parents=True, exist_ok=True)
    (out / "data.json").write_text(txt, encoding="utf-8")
    template = (HERE / "templates" / "positional_strategies_page.html").read_text(encoding="utf-8")
    (out / "index.html").write_text(template.replace("/*DATA_JSON*/null", txt.replace("</", "<\\/")),
                                    encoding="utf-8")
    print(f"Wrote {out / 'index.html'} ({(out / 'index.html').stat().st_size / 1e6:.1f} MB)")
    for name in order:
        print(f"  {name:22s}", "  ".join(f"{k}: P={m['prec']:.3f} R={m['rec']:.3f} EF={m['enr']:.2f}"
                                          for k, m in overall[name].items() if m))
    print("  diff:", diff)
    for m in data["exp"]["metrics"]:
        print(f"  EXP {m['name']:26s} TP={m['tp']:2d} FP={m['fp']:2d} FN={m['fn']:2d} TN={m['tn']:2d} "
              f"P={m['prec']} R={m['rec']} F1={m['f1']:.3f}")
    if a.paper_exp.exists():
        # R4-R6 use no references, so they must reproduce the original retrospective exactly.
        orig = pd.read_csv(a.paper_exp).set_index("composition")
        bad = [(r["f"], g) for r, row in zip(exp_rows, EXP41) for g in ("R4", "R5", "R6")
               if int(orig.loc[row.composition, f"pass_{g}"]) != r["geo"][g]]
        print(f"  R4-R6 vs original retrospective: {len(bad)} mismatches {bad[:5]}")


if __name__ == "__main__":
    main()
