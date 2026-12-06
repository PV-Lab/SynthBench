#!/usr/bin/env python3
"""make_paper_figures.py - regenerate the paper's Figures 3-5 in one folder.

Runs every step from the inputs in data/ and writes nothing outside the run
folder (data/ and earlier output folders are left untouched):

  1. Evaluated MP list: clean single-anion set + groups A-C
     (analysis_scripts/build_extended_ternary_list.py)
  2. Experimental retrospective (41 compounds, leave-one-out) against the same
     database reference as step 3: the ICSD halides of that list  -> Figure 3
  3. R1-R3 on that list with leave-one-out (run_mp_scale_extended.py)
  4. Global view of the filters (analysis_scripts/fig4_redraw_v3.py)  -> Figure 4
  5. Chemistry-class view (analysis_scripts/fig4_class_enrichment.py) -> Figure 5
  6. figure_captions.txt for Figures 4 and 5, filled from this run's metrics

Output folder layout:
  <out>/Figure3.pdf/.png, Figure4.pdf/.png, Figure5.pdf/.png
  <out>/figure_captions.txt
  <out>/work/...            intermediate tables, metrics and logs

Usage:
    python make_paper_figures.py                       # output_data/paper_figures_<date>
    python make_paper_figures.py --out output_data/paper_figures_final
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PY = sys.executable
CAP = "∩"


def run(step, cmd, log_dir):
    print(f"[{time.strftime('%H:%M:%S')}] {step}", flush=True)
    log = log_dir / f"{step.split()[0]}.log"
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run([PY, "-W", "ignore", *map(str, cmd)], cwd=HERE, stdout=fh,
                              stderr=subprocess.STDOUT, env={**__import__("os").environ,
                                                             "PYTHONIOENCODING": "utf-8"})
    if proc.returncode != 0:
        sys.exit(f"FAILED: {step} (exit {proc.returncode}); see {log}")


def copy_figure(src_stem: Path, dst_stem: Path):
    for ext in (".pdf", ".png"):
        shutil.copyfile(src_stem.with_suffix(ext), dst_stem.with_suffix(ext))


def captions(per_row: Path, fig4_metrics: Path, fig5_metrics: Path, ehull: float) -> str:
    rows = pd.read_csv(per_row)
    m4 = pd.read_csv(fig4_metrics).set_index("selection")
    m5 = pd.read_csv(fig5_metrics)
    n, n_pos = len(rows), int((rows.icsd_positive == 1).sum())
    n_r2 = int(rows.pass_R2.notna().sum())
    base = n_pos / n
    combo_r1 = (rows.pass_R1R2R3.dropna() == (rows.pass_R2 * rows.pass_R3).dropna()
                .reindex(rows.pass_R1R2R3.dropna().index)).all()
    gain = m4.loc["on-hull + R3 minus on-hull (precision)"]
    rec_cost = m4.loc["on-hull", "rec"] - m4.loc["on-hull + R3", "rec"]
    meV = f"{ehull * 1000:g}"
    sizes = m5.drop_duplicates("class").set_index("class")
    small = [f"{c}, {int(sizes.loc[c, 'n_pos'])}" for c in sizes.index
             if c != "All classes" and sizes.loc[c, "n_pos"] < 30]
    zero = sorted(m5.loc[(m5.selection == "R2") & (m5.prec == 0), "class"])

    fig4 = (
        f"FIGURE 4\n\n"
        f"Composition filters and thermodynamic stability applied to {n:,} Materials Project "
        f"ternaries. The population comprises all ternaries whose oxidation states identify one or "
        f"two anions unambiguously ({n_pos:,} present in ICSD, {n - n_pos:,} absent; ICSD base rate "
        f"{base:.3f}). R1-R3 are evaluated at HR = 10% in the strict regime with leave-one-out: each "
        f"compound's own formula is excluded from its R1, R2 and R3 references. On-hull denotes "
        f"E_hull <= {meV} meV/atom.\n"
        f"(a) Outcome of each selection for compounds present in ICSD (left) and absent from ICSD "
        f"(right). True positive: present in ICSD and kept; false negative: present in ICSD and "
        f"rejected; false positive: absent from ICSD and kept; true negative: absent from ICSD and "
        f"rejected. Grey segments mark compounds for which the selection cannot be evaluated: R2 "
        f"requires a Shannon radius for every ion, which is unavailable for {n - n_r2:,} compounds "
        f"(pnictides, carbides, hydrides, silicides, and mixed-anion compounds containing these "
        f"anions)."
        + (f" R1{CAP}R2{CAP}R3 is identical to R2{CAP}R3 for every compound, because under "
           f"leave-one-out R1 removes no composition that R2 and R3 both keep; the combination is "
           f"therefore shown as R2{CAP}R3." if combo_r1 else "")
        + f"\n(b) Precision (fraction of kept compounds that are present in ICSD) against recall "
        f"(fraction of ICSD-present compounds that are kept). The right axis expresses precision as "
        f"enrichment, precision divided by the base rate of all {n:,} compounds ({base:.3f}). Grey "
        f"curves are F1 contours; the dotted line is the base rate. Error bars are bootstrap 95% "
        f"intervals (1,000 resamples). Hollow markers (*) are selections involving R2, computed on "
        f"the {n_r2:,} compounds where R2 is defined. The arrow shows the effect of adding R3 to "
        f"on-hull: precision increases by {gain.prec:.3f} (95% CI {gain.prec_lo:.3f} to "
        f"{gain.prec_hi:.3f}) at a recall cost of {rec_cost:.3f}.\n"
    )
    fig5 = (
        f"FIGURE 5\n\n"
        f"Enrichment of composition and stability selections by chemistry class, for the same "
        f"{n:,} compounds as Figure 4. Chemistry classes are assigned from the oxidation states: "
        f"single-anion classes by the identity of the anion, two-anion classes by the anion pair. "
        f"Rows are ordered by class size; \"All classes\" is the full population. Numbers in "
        f"brackets give [compounds; compounds present in ICSD]. Enrichment is precision divided by "
        f"the base rate of the same compounds (the fraction present in ICSD within the class, over "
        f"the compounds where the selection is defined); 1 (dotted line) corresponds to chance. The "
        f"horizontal axis is logarithmic. Error bars are bootstrap 95% intervals (1,000 resamples). "
        f"\"(no R2)\" marks classes whose anion has no Shannon radius, for which R2 cannot be "
        f"evaluated; \"mixed with P, As, C, Si or H\" denotes two-anion compounds in which one "
        f"anion is P, As, C, Si or H."
        + (f" For {', '.join(zero)}, R2 keeps no ICSD-present compound (enrichment 0), which cannot "
           f"be shown on the logarithmic axis." if zero else "")
        + (f" Classes with few ICSD-present compounds ({'; '.join(small)}) have wide intervals."
           if small else "")
        + f" HR = 10%, strict regime, leave-one-out on R1-R3; on-hull denotes E_hull <= {meV} "
        f"meV/atom.\n"
    )
    return fig4 + "\n\n" + fig5


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=f"output_data/paper_figures_{date.today():%Y%m%d}")
    ap.add_argument("--ehull", type=float, default=0.001)
    ap.add_argument("--boot", type=int, default=1000)
    a = ap.parse_args()

    out = (HERE / a.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit(f"{out} already exists and is not empty; choose another --out")
    work = out / "work"
    logs = work / "logs"
    logs.mkdir(parents=True)
    t0 = time.time()

    run("extended_list build (clean + groups A-C)",
        ["analysis_scripts/build_extended_ternary_list.py",
         "--out", work / "extended_ternaries.csv", "--audit-dir", work / "extended_audit"], logs)
    run("experimental retrospective (Figure 3)",
        ["run_experimental.py", "--reference", "icsd-db",
         "--candidates", work / "extended_ternaries.csv", "--out-dir", work / "exp41_icsddb"],
        logs)
    run("mp_scale R1-R3 with leave-one-out",
        ["run_mp_scale_extended.py", "--candidates", work / "extended_ternaries.csv",
         "--out-dir", work / "mp_scale", "--skip-figures"], logs)
    per_row = work / "mp_scale" / "mp_eval_per_row.csv"
    run("figure4 global view",
        ["analysis_scripts/fig4_redraw_v3.py", per_row, work / "fig4",
         "--ehull", a.ehull, "--boot", a.boot], logs)
    run("figure5 class view",
        ["analysis_scripts/fig4_class_enrichment.py", per_row, work / "fig5",
         "--ehull", a.ehull, "--boot", a.boot], logs)

    copy_figure(work / "exp41_icsddb" / "Figure3_redraw", out / "Figure3")
    copy_figure(work / "fig4" / "Figure4_v3", out / "Figure4")
    copy_figure(work / "fig5" / "Figure4_class_enrichment", out / "Figure5")
    (out / "figure_captions.txt").write_text(
        captions(per_row, work / "fig4" / "Figure4_v3_metrics.csv",
                 work / "fig5" / "Figure4_class_enrichment_metrics.csv", a.ehull),
        encoding="utf-8")
    print(f"[{time.strftime('%H:%M:%S')}] done in {time.time() - t0:.0f}s -> {out}")
    for f in sorted(out.glob("*.*")):
        print(f"  {f.name}")


if __name__ == "__main__":
    main()
