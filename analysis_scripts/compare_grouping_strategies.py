#!/usr/bin/env python3
"""Compare grouping strategies 2, 4 and 5 and build the data for the comparison page.

Reads <dir>/s2_v042/strategy2_per_row.csv (+ passing parquet), <dir>/s4_classes and
<dir>/s5_no_grouping (per_row.csv + passing_refs.parquet) and writes:

  <dir>/comparison/summary.json       overall, per-class and provenance metrics
  <dir>/comparison/explorer.json      per-compound references for the explorer
  <dir>/comparison/overall.csv, per_class.csv, provenance.csv

All metrics are on the 15,335 compounds of the extended list (strategy 2 rows
joined by formula), each selection on the compounds where it is defined.
Precision intervals are bootstrap 95% (1,000 resamples). on-hull: E_hull <= 1 meV/atom.

Usage:
    python analysis_scripts/compare_grouping_strategies.py --dir output_data/grouping_strategies
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

STRATS = {"s2": "2 · v0.4.2 classes", "s4": "4 · Oxidation-state classes", "s5": "5 · No grouping"}
SELECTIONS = ["R1", "R2", "R3", "R2∩R3", "on-hull", "on-hull + R3"]
EHULL = 0.001


def selection_columns(d):
    out = {}
    out["R1"] = d["pass_R1"].astype(float)
    out["R2"] = pd.to_numeric(d["pass_R2"], errors="coerce")
    out["R3"] = pd.to_numeric(d["pass_R3"], errors="coerce")
    both = out["R2"].notna() & out["R3"].notna()
    out["R2∩R3"] = np.where(both, ((out["R2"] == 1) & (out["R3"] == 1)).astype(float), np.nan)
    hull = (d["energy_above_hull"] <= EHULL).astype(float)
    out["on-hull"] = hull
    out["on-hull + R3"] = np.where(out["R3"].notna(), ((hull == 1) & (out["R3"] == 1)).astype(float), np.nan)
    return pd.DataFrame(out, index=d.index)


def metrics(sel, y, rng, n_boot=1000):
    d = sel.notna().to_numpy()
    s = (sel == 1).to_numpy()
    y = y.to_numpy().astype(bool)
    if d.sum() == 0:
        return None
    idx = rng.integers(0, len(y), size=(n_boot, len(y)))
    def p_of(ss, yy, dd):
        with np.errstate(invalid="ignore", divide="ignore"):
            tp = (ss & yy & dd).sum(-1)
            kept = (ss & dd).sum(-1)
            npos = (yy & dd).sum(-1)
            return tp / kept, tp / npos, (tp / kept) / (npos / dd.sum(-1))
    p, r, e = p_of(s, y, d)
    pb, _, eb = p_of(s[idx], y[idx], d[idx])
    return dict(n=int(d.sum()), kept=int((s & d).sum()), prec=float(p), rec=float(r), enr=float(e),
                prec_lo=float(np.nanpercentile(pb, 2.5)), prec_hi=float(np.nanpercentile(pb, 97.5)),
                enr_lo=float(np.nanpercentile(eb, 2.5)), enr_hi=float(np.nanpercentile(eb, 97.5)),
                base=float(y[d].mean()))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="output_data/grouping_strategies", type=Path)
    a = ap.parse_args()
    D = a.dir
    out = D / "comparison"
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)

    s4 = pd.read_csv(D / "s4_classes" / "per_row.csv")
    s5 = pd.read_csv(D / "s5_no_grouping" / "per_row.csv").set_index("formula").loc[s4.formula].reset_index()
    s2_all = pd.read_csv(D / "s2_v042" / "strategy2_per_row.csv")
    s2 = s2_all.set_index("composition").reindex(s4.formula_pretty)
    s2 = s2.reset_index().rename(columns={"composition": "formula_pretty"})
    s2["energy_above_hull"] = s4["energy_above_hull"].to_numpy()
    s2["icsd_positive"] = s4["icsd_positive"].to_numpy()
    s2["pass_R1"] = s2["pass_R1"].astype(float)
    base = s4[["formula", "formula_pretty", "chem_class", "group", "icsd_positive", "energy_above_hull"]]
    y = base["icsd_positive"] == 1
    tables = {"s2": s2, "s4": s4, "s5": s5}
    sels = {k: selection_columns(v) for k, v in tables.items()}

    # ---- overall -----------------------------------------------------------
    overall = []
    for k in STRATS:
        for name in SELECTIONS:
            m = metrics(sels[k][name], y, rng)
            if m:
                overall.append({"strategy": k, "selection": name, **m})
    # strategy 2 on its own full v0.4.2 population, for reference
    full = s2_all.copy()
    full_sel = selection_columns(full)
    y_full = full["icsd_positive"] == 1
    for name in ["R1", "R2", "R3", "R2∩R3", "on-hull + R3"]:
        m = metrics(full_sel[name], y_full, rng)
        if m:
            overall.append({"strategy": "s2_full", "selection": name, **m})

    # ---- per class -------------------------------------------------------------
    per_class = []
    for cls, idx in base.groupby("chem_class").groups.items():
        for k in STRATS:
            for name in ["R2", "R3", "on-hull + R3"]:
                m = metrics(sels[k][name].loc[idx], y.loc[idx], rng, n_boot=500)
                if m:
                    per_class.append({"chem_class": cls, "strategy": k, "selection": name, **m})

    # ---- provenance (strategy 5) and gains/losses vs strategy 4 ------------------
    p5 = pd.read_parquet(D / "s5_no_grouping" / "passing_refs.parquet")
    p5["same_class"] = p5["reference_class"] == p5["candidate_class"]
    prov = []
    for fid in ("R2", "R3"):
        g = p5[p5["filter"] == fid].groupby("candidate")["same_class"].agg(["any", "all", "size", "sum"])
        cat = np.where(g["all"], "own class only", np.where(g["any"], "own and other classes",
                                                            "other classes only"))
        cdf = pd.DataFrame({"candidate": g.index.to_numpy(), "category": cat,
                            "n_refs": g["size"].to_numpy(), "n_same": g["sum"].to_numpy()})
        cdf = cdf.merge(base[["formula", "icsd_positive", "chem_class"]], left_on="candidate",
                        right_on="formula")
        for c, sub in cdf.groupby("category"):
            prov.append({"filter": fid, "category": c, "compounds": len(sub),
                         "icsd_rate": float(sub.icsd_positive.mean()),
                         "mean_refs": float(sub.n_refs.mean())})
        pairs = p5[p5["filter"] == fid]
        prov.append({"filter": fid, "category": "_pairs", "compounds": int(len(pairs)),
                     "icsd_rate": float(pairs["same_class"].mean()), "mean_refs": None})
        for c4, c5, label in [(1, 0, "pass with classes only"), (0, 1, "pass without classes only"),
                              (1, 1, "pass both"), (0, 0, "fail both")]:
            m = (pd.to_numeric(s4[f"pass_{fid}"], errors="coerce") == c4) & \
                (pd.to_numeric(s5[f"pass_{fid}"], errors="coerce") == c5)
            prov.append({"filter": fid, "category": f"flip:{label}", "compounds": int(m.sum()),
                         "icsd_rate": float(y[m].mean()) if m.any() else None, "mean_refs": None})
    # cross-class share by candidate class
    by_class = (p5.groupby(["filter", "candidate_class"])["same_class"].mean().rename("same_share")
                .reset_index())

    # ---- explorer ----------------------------------------------------------------
    pass4 = pd.read_parquet(D / "s4_classes" / "passing_refs.parquet")
    top = {}
    for k, pdf in (("s4", pass4), ("s5", p5)):
        pdf = pdf.sort_values("worst_site_pct")
        top[k] = {(c, f): [[r, s] for r, s in zip(g.reference.head(5), g.worst_site_pct.head(5))]
                  for (c, f), g in pdf.groupby(["candidate", "filter"])}

    def v(x):
        if x is None or (isinstance(x, float) and np.isnan(x)) or x == "":
            return None
        return x.item() if hasattr(x, "item") else x

    explorer = []
    for i, r in base.iterrows():
        e = {"f": r.formula_pretty, "c": r.chem_class, "y": int(r.icsd_positive),
             "h": round(float(r.energy_above_hull), 4)}
        q2 = s2.loc[i]
        e["s2"] = {"cls": v(q2.get("chem_class_v042")), "r1": v(q2.get("pass_R1")),
                   "r2": v(pd.to_numeric(q2.get("pass_R2"), errors="coerce")),
                   "r3": v(pd.to_numeric(q2.get("pass_R3"), errors="coerce")),
                   "n": v(q2.get("n_refs_compared")),
                   "R2": [[v(q2.get(f"R2_{s}_closest")), v(q2.get(f"R2_{s}_diff"))] for s in "ABX"],
                   "R3": [[v(q2.get(f"R3_{s}_closest")), v(q2.get(f"R3_{s}_diff"))] for s in "ABX"]}
        for k, t in (("s4", s4), ("s5", s5)):
            q = t.loc[i]
            e[k] = {"r1": int(q.pass_R1), "n1": int(q.n_R1_refs)}
            for fid in ("R2", "R3"):
                e[k][fid] = {"p": v(pd.to_numeric(q[f"pass_{fid}"], errors="coerce")),
                             "c": v(q[f"{fid}_closest"]), "s": v(q[f"{fid}_closest_pct"]),
                             "n": int(q[f"{fid}_n_compared"]), "k": int(q[f"{fid}_n_passing"]),
                             "t": top[k].get((r.formula, fid), [])}
        explorer.append(e)

    summary = {"n": int(len(base)), "n_icsd": int(y.sum()), "overall": overall,
               "per_class": per_class, "provenance": prov,
               "same_share_by_class": by_class.to_dict(orient="records"),
               "class_sizes": base.groupby("chem_class").size().to_dict(),
               "s2_full_n": int(len(s2_all)),
               "s2_defined_overlap": int(pd.to_numeric(s2["pass_R3"], errors="coerce").notna().sum())}
    # Strict JSON: undefined metrics (NaN/inf) become null, which browsers can parse.
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(x) for k, x in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(x) for x in o]
        if hasattr(o, "item"):
            o = o.item()
        if isinstance(o, float) and not np.isfinite(o):
            return None
        return o
    summary_txt = json.dumps(clean(summary), allow_nan=False)
    explorer_txt = json.dumps(clean(explorer), separators=(",", ":"), allow_nan=False)
    (out / "summary.json").write_text(summary_txt, encoding="utf-8")
    (out / "explorer.json").write_text(explorer_txt, encoding="utf-8")
    # Self-contained page: data embedded, so it also works opened from disk.
    template = (Path(__file__).resolve().parent / "templates" / "grouping_strategies_page.html").read_text(encoding="utf-8")
    page = (template.replace("/*SUMMARY_JSON*/null", summary_txt.replace("</", "<\\/"))
                    .replace("/*EXPLORER_JSON*/null", explorer_txt.replace("</", "<\\/")))
    (out / "index.html").write_text(page, encoding="utf-8")
    pd.DataFrame(overall).to_csv(out / "overall.csv", index=False)
    pd.DataFrame(per_class).to_csv(out / "per_class.csv", index=False)
    pd.DataFrame(prov).to_csv(out / "provenance.csv", index=False)
    print(pd.DataFrame(overall).pivot_table(index="selection", columns="strategy",
                                            values=["prec", "rec", "enr"]).round(3).to_string())
    print(pd.DataFrame(prov).to_string(index=False))
    print(f"explorer.json {(out / 'explorer.json').stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
