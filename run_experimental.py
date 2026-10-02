"""run_experimental.py — 41-compound experimental retrospective.

Usage:
    python run_experimental.py [--out-dir OUT] [--reference {LIT78,LITmp_AlkPnX}]

For each of the 41 V1.0 experimental compositions, evaluates pass/fail for
every filter (R1-R6 + R1∩R2∩R3) across HR ∈ {1, 5, 10, 15, 20, 25, 30}%
against the chosen reference set using leave-one-out (LOO) methodology.
Each compound is excluded from its own reference pool during evaluation.
Writes CSVs to OUT.

Reference sets:
  - LIT78         legacy hand-curated 78 compounds (v0.2.x)
  - LITmp_AlkPnX  v0.3 canonical MP-derived 102 compounds (default)
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Dict, List, Tuple

HERE = Path(__file__).resolve().parent
ANALYSIS_SCRIPTS = HERE / "analysis_scripts"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from synthbench import (
    r1_stoichiometry, r2_ionic_radii, r3_electronegativity,
    r4_octahedral_factor, r5_goldschmidt, r6_bartel_tau,
)
from synthbench.datasets import (
    LIT78, LITmp_AlkPnX, EXP41, ExperimentalRow, candidate_oxidation_states,
)

HR_GRID = [1.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0]
FILTER_IDS = [
    # Individual filters
    "R1", "R2", "R3", "R4", "R5", "R6",
    # Pairwise combinations
    "R1R2", "R1R3", "R2R3",
    # Triple combination
    "R1R2R3",
    # Extended combinations
    "R1R2R3R4", "R1R2R3R5", "R1R2R3R6",
    # All filters
    "ALL"
]

REFERENCE_SETS = {
    "LIT78":         (LIT78,         "exp41_LIT78"),
    "LITmp_AlkPnX":  (LITmp_AlkPnX,  "exp41_LITmp"),
}


def evaluate_filters(
    row: ExperimentalRow,
    hr: float,
    reference: list,
    coordination_numbers: Dict[str, int] = None,
) -> Dict[str, bool]:
    """Pass/fail for every filter on one composition at one HR%."""
    ox = candidate_oxidation_states(row)
    ref_stoichs = [r.stoichiometry for r in reference]
    f1 = r1_stoichiometry(row.composition, hr, ref_stoichs).passed
    f2 = r2_ionic_radii(row.composition, hr, reference, ox, coordination_numbers).passed
    f3 = r3_electronegativity(row.composition, hr, reference, ox).passed
    f4 = r4_octahedral_factor(row.composition, hr, ox, coordination_numbers).passed
    f5 = r5_goldschmidt(row.composition, hr, ox, coordination_numbers).passed
    f6 = r6_bartel_tau(row.composition, hr, ox, coordination_numbers).passed
    return {
        "R1": f1, "R2": f2, "R3": f3, "R4": f4, "R5": f5, "R6": f6,
        # Pairwise combinations
        "R1R2": f1 and f2,
        "R1R3": f1 and f3,
        "R2R3": f2 and f3,
        # Triple combination
        "R1R2R3": f1 and f2 and f3,
        # Extended combinations
        "R1R2R3R4": f1 and f2 and f3 and f4,
        "R1R2R3R5": f1 and f2 and f3 and f5,
        "R1R2R3R6": f1 and f2 and f3 and f6,
        # All filters
        "ALL": f1 and f2 and f3 and f4 and f5 and f6,
    }


def confusion_metrics(passes: List[bool], successes: List[bool]) -> Tuple[float, float, float]:
    """Return (precision, recall, R1) for a 'PASS=predicted-synthesizable' regime."""
    tp = sum(p and s for p, s in zip(passes, successes))
    fp = sum(p and not s for p, s in zip(passes, successes))
    fn = sum((not p) and s for p, s in zip(passes, successes))
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0.0
    return precision, recall, f1


def run_loo_regime(out_dir: Path, reference: list, file_prefix: str):
    """Leave-one-out: drop any reference entry matching row's composition.

    Returns:
        tuple: (rows_all_hr, rows_hr10, path_all_hr, path_hr10)
    """
    rows_all_hr: List[Dict] = []
    rows_hr10: List[Dict] = []

    for hr in HR_GRID:
        for row in EXP41:
            loo_ref = [r for r in reference if r.formula != row.composition]
            verdicts = evaluate_filters(row, hr, loo_ref)
            record = {
                "fig": row.fig, "composition": row.composition,
                "stoichiometry": str(row.stoichiometry),
                "outcome": row.outcome, "is_success": int(row.is_success),
                "hr_percent": hr,
                **{f"pass_{k}": int(v) for k, v in verdicts.items()},
            }
            rows_all_hr.append(record)
            if hr == 10.0:
                rows_hr10.append(record)

    path_all_hr = out_dir / f"{file_prefix}_LOO_all_HR.csv"
    path_hr10 = out_dir / f"{file_prefix}_LOO_HR10pct.csv"
    _write_csv(path_all_hr, rows_all_hr)
    _write_csv(path_hr10, rows_hr10)
    return rows_all_hr, rows_hr10, path_all_hr, path_hr10


def _write_csv(path: Path, rows: List[Dict]):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for r in rows:
            writer.writerow(r)
    print(f"Wrote {path}  ({len(rows)} rows)")


def summarize_hr10(rows_hr10: List[Dict], label: str):
    """Print precision/recall/R1 for each filter at HR=10%."""
    print(f"\n=== Summary @ HR=10% — {label} ===")
    successes = [r["is_success"] == 1 for r in rows_hr10]

    # No-filter baseline (everything predicted to be synthesizable)
    p, r, f1 = confusion_metrics([True] * len(rows_hr10), successes)
    print(f"  {'no-filter':<10s}  P={p:.3f}  R={r:.3f}  F1={f1:.3f}  "
          f"PASS={len(rows_hr10)}/{len(rows_hr10)}")

    for fid in FILTER_IDS:
        passes = [r[f"pass_{fid}"] == 1 for r in rows_hr10]
        p, r, f1 = confusion_metrics(passes, successes)
        n_pass = sum(passes)
        n_succ_pass = sum(passes[i] and successes[i] for i in range(len(passes)))
        print(f"  {fid:<10s}  P={p:.3f}  R={r:.3f}  F1={f1:.3f}  "
              f"PASS={n_pass}/{len(rows_hr10)}  (successes retained: {n_succ_pass}/10)")


def generate_results_summary(csv_path: Path, out_dir: Path) -> Path:
    """Generate markdown summary of results.

    Args:
        csv_path: Path to LOO HR10% CSV
        out_dir: Output directory

    Returns:
        Path to generated markdown file
    """
    print(f"\n=== Generating results summary ===")

    import pandas as pd
    from datetime import datetime

    df = pd.read_csv(csv_path)
    successes = df['is_success'] == 1
    n_success = successes.sum()
    n_failure = len(successes) - n_success

    # Compute metrics for all filters
    filter_stats = []
    filter_list = [
        ('R1', 'Stoichiometry'),
        ('R2', 'Ionic radii'),
        ('R3', 'Electronegativity'),
        ('R4', 'Octahedral factor'),
        ('R5', 'Goldschmidt'),
        ('R6', 'Bartel τ'),
        ('R1R2', 'R1∩R2'),
        ('R1R3', 'R1∩R3'),
        ('R2R3', 'R2∩R3'),
        ('R1R2R3', 'R1∩R2∩R3'),
        ('R1R2R3R4', 'R1∩R2∩R3∩R4'),
        ('ALL', 'All filters'),
    ]

    for fid, fname in filter_list:
        col = f'pass_{fid}'
        if col not in df.columns:
            continue
        passes = df[col] == 1
        total_pass = passes.sum()
        succ_retained = (passes & successes).sum()
        tp = succ_retained
        fp = total_pass - tp
        fn = n_success - tp
        precision = tp / total_pass if total_pass > 0 else 0
        recall = tp / n_success if n_success > 0 else 0
        f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0
        filter_stats.append({
            'id': fid, 'name': fname, 'passes': total_pass, 'succ_retained': succ_retained,
            'precision': precision, 'recall': recall, 'f1': f1
        })

    # Generate markdown
    md_path = out_dir / 'experimental_results_analysis.md'

    with open(md_path, 'w', encoding='utf-8') as f:
        f.write(f"# Experimental Results Analysis: 41-Compound Retrospective (Leave-One-Out, HR=10%)\n\n")
        f.write(f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")
        f.write(f"**Data source:** {csv_path.name}\n\n")

        f.write("## Executive Summary\n\n")
        f.write(f"This analysis evaluates six synthesis prediction filters (R1-R6) and their combinations ")
        f.write(f"on 41 ternary halide perovskite compounds ({n_success} successful, {n_failure} failed) ")
        f.write(f"using leave-one-out (LOO) cross-validation at HR=10%.\n\n")

        # Find best performers
        individual = [s for s in filter_stats if s['id'] in ['R1','R2','R3','R4','R5','R6']]
        combined = [s for s in filter_stats if s['id'] not in ['R1','R2','R3','R4','R5','R6']]
        best_individual = max(individual, key=lambda x: x['f1'])
        best_combined = max(combined, key=lambda x: x['f1'])

        f.write(f"**Key findings:**\n")
        f.write(f"- Best individual filter: {best_individual['name']} (F1={best_individual['f1']:.3f}, ")
        f.write(f"P={best_individual['precision']:.3f}, R={best_individual['recall']:.3f})\n")
        f.write(f"- Best combined filter: {best_combined['name']} (F1={best_combined['f1']:.3f}, ")
        f.write(f"P={best_combined['precision']:.3f}, R={best_combined['recall']:.3f})\n\n")

        f.write("## Individual Filter Performance\n\n")
        f.write("| Filter | Passes | Succ. Retained | Precision | Recall | F1 |\n")
        f.write("|--------|--------|----------------|-----------|--------|----|\n")
        f.write(f"| Baseline | {len(df)}/{len(df)} | {n_success}/{n_success} | ")
        f.write(f"{n_success/len(df):.3f} | 1.000 | {2*(n_success/len(df))/(1+n_success/len(df)):.3f} |\n")
        for s in individual:
            f.write(f"| {s['name']} | {s['passes']}/{len(df)} | {s['succ_retained']}/{n_success} | ")
            f.write(f"{s['precision']:.3f} | {s['recall']:.3f} | {s['f1']:.3f} |\n")

        f.write("\n## Combined Filter Performance\n\n")
        f.write("| Filter Combination | Passes | Succ. Retained | Precision | Recall | F1 |\n")
        f.write("|-------------------|--------|----------------|-----------|--------|----|\n")
        for s in combined:
            f.write(f"| {s['name']} | {s['passes']}/{len(df)} | {s['succ_retained']}/{n_success} | ")
            f.write(f"{s['precision']:.3f} | {s['recall']:.3f} | {s['f1']:.3f} |\n")

        f.write("\n## Key Insights\n\n")

        # R2 vs R3
        r2_stats = next((s for s in filter_stats if s['id'] == 'R2'), None)
        r3_stats = next((s for s in filter_stats if s['id'] == 'R3'), None)
        if r2_stats and r3_stats:
            f.write(f"1. **Ionic radii (R2) and electronegativity (R3)** show ")
            if abs(r2_stats['f1'] - r3_stats['f1']) < 0.01:
                f.write(f"nearly identical performance (F1≈{r2_stats['f1']:.2f}), ")
                f.write(f"suggesting partially redundant chemical compatibility information.\n\n")
            else:
                f.write(f"different performance: R2 F1={r2_stats['f1']:.3f}, R3 F1={r3_stats['f1']:.3f}.\n\n")

        # R2R3 performance
        r2r3_stats = next((s for s in filter_stats if s['id'] == 'R2R3'), None)
        if r2r3_stats and r2r3_stats['precision'] >= 0.99:
            f.write(f"2. **R2∩R3 combination achieves perfect/near-perfect precision** ({r2r3_stats['precision']:.3f}) ")
            f.write(f"with {r2r3_stats['recall']:.1%} recall, eliminating all/most false positives ")
            f.write(f"while retaining {r2r3_stats['succ_retained']}/{n_success} successes.\n\n")

        # Geometric filters
        r5_stats = next((s for s in filter_stats if s['id'] == 'R5'), None)
        r6_stats = next((s for s in filter_stats if s['id'] == 'R6'), None)
        if r5_stats and r6_stats:
            f.write(f"3. **Oxide-derived geometric filters fail for halides:** ")
            f.write(f"R5 (Goldschmidt) F1={r5_stats['f1']:.3f}, ")
            f.write(f"R6 (Bartel τ) F1={r6_stats['f1']:.3f}, ")
            f.write(f"indicating need for chemistry-specific calibration.\n\n")

        f.write("## Recommendations\n\n")
        f.write(f"1. **For maximum precision:** Use {best_combined['name']} ")
        f.write(f"(P={best_combined['precision']:.3f}, F1={best_combined['f1']:.3f})\n")
        f.write(f"2. **For broader screening:** Use R1∩R2∩R3 for balanced precision/recall\n")
        f.write(f"3. **Avoid geometric filters** (R4-R6) for halide systems without recalibration\n\n")

        f.write("---\n\n")
        f.write(f"**Analysis date:** {datetime.now().strftime('%Y-%m-%d')}\n")
        f.write(f"**Leave-One-Out evaluation:** Each compound excluded from its reference pool\n")
        f.write(f"**Reference set:** LITmp_AlkPnX (102 MP-derived alkali-pnictide-halide compounds)\n")

    print(f"Wrote {md_path}")
    return md_path


def run_external_analysis(csv_path: Path, out_dir: Path) -> bool:
    """Run the figure generation analysis.

    Args:
        csv_path: Path to the LOO HR10% CSV file
        out_dir: Output directory for figures

    Returns:
        bool: True if successful, False otherwise
    """
    print(f"\n=== Running figure generation ===")

    try:
        # Import the analysis module
        import importlib.util
        analysis_script = ANALYSIS_SCRIPTS / "fig3_redraw.py"

        if not analysis_script.exists():
            print(f"Warning: Analysis script not found at {analysis_script}")
            return False

        # Load the module
        spec = importlib.util.spec_from_file_location("fig3_redraw", analysis_script)
        fig3_module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(fig3_module)

        # Load confusion data
        print(f"Loading LOO results from {csv_path}")
        confusion_data, n_success, n_failure, grid = fig3_module.load_confusion_data(str(csv_path))

        print(f"\nComputed confusion matrices for {len(confusion_data)} filters:")
        print(f"{'Filter':<25} {'TP':<4} {'FP':<4} {'FN':<4} {'TN':<4} {'Prec':<6} {'Recall':<6} {'F1':<6}")
        print("-" * 75)

        for name, tp, fp, fn, tn in confusion_data:
            p = tp / (tp + fp) if (tp + fp) > 0 else 0
            r = tp / (tp + fn) if (tp + fn) > 0 else 0
            f1 = 2 * p * r / (p + r) if (p + r) > 0 else 0
            print(f"{name:<25} {tp:<4} {fp:<4} {fn:<4} {tn:<4} {p:<6.3f} {r:<6.3f} {f1:<6.3f}")

        print("\nGenerating figure...")
        rows = fig3_module.collapse_duplicates(confusion_data)
        fig = fig3_module.create_figure(rows, n_success, n_failure, grid)

        # Save outputs
        out_dir.mkdir(parents=True, exist_ok=True)
        pdf_path = out_dir / 'Figure3_redraw.pdf'
        png_path = out_dir / 'Figure3_redraw.png'

        fig.savefig(str(pdf_path), bbox_inches='tight')
        fig.savefig(str(png_path), dpi=200, bbox_inches='tight')

        print(f"\nSaved figures:")
        print(f"  {pdf_path}")
        print(f"  {png_path}")

        print("\nDone!")

        return True

    except ImportError as e:
        print(f"Error: matplotlib not available - {e}")
        print("Skipping figure generation. Install matplotlib to generate figures.")
        return False
    except Exception as e:
        print(f"Error running analysis: {e}")
        import traceback
        traceback.print_exc()
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", default="output_data/exp41_LITmp",
                        help="directory where CSVs are written")
    parser.add_argument("--reference", default="LITmp_AlkPnX",
                        choices=list(REFERENCE_SETS.keys()),
                        help="reference set for R2/R3 (default: LITmp_AlkPnX)")
    parser.add_argument("--skip-analysis", action="store_true",
                        help="skip automatic analysis and summary generation")
    args = parser.parse_args()

    reference, file_prefix = REFERENCE_SETS[args.reference]
    out_dir = Path(args.out_dir)

    print(f"=== 41-compound experimental retrospective (Leave-One-Out) ===")
    print(f"Reference set: {args.reference} ({len(reference)} compounds)")
    print(f"Experimental rows: {len(EXP41)} (9 pure + 1 mixed + 31 did-not-form = 10 successes)")
    print(f"HR grid: {HR_GRID}")
    print()

    print(f">>> Leave-one-out evaluation ({args.reference})")
    _, hr10_loo, path_all_hr, path_hr10 = run_loo_regime(out_dir, reference, file_prefix)
    summarize_hr10(hr10_loo, f"{args.reference} LOO")

    if not args.skip_analysis:
        # Generate markdown summary
        md_path = generate_results_summary(path_hr10, out_dir)

        # Run external analysis script to generate figures
        analysis_success = run_external_analysis(path_hr10, out_dir)

        print(f"\n=== Pipeline complete ===")
        print(f"CSV files:")
        print(f"  {path_all_hr}")
        print(f"  {path_hr10}")
        print(f"\nMarkdown summary:")
        print(f"  {md_path}")

        if analysis_success:
            # List the expected output files
            pdf_path = out_dir / 'Figure3_redraw.pdf'
            png_path = out_dir / 'Figure3_redraw.png'
            print(f"\nFigures:")
            print(f"  {pdf_path}")
            print(f"  {png_path}")
        else:
            print(f"\nNote: Figure generation failed. To generate figures manually, run:")
            print(f"  python analysis_scripts/fig3_redraw.py {path_hr10} {out_dir}")
    else:
        print("\nSkipping analysis and summary generation (--skip-analysis)")


if __name__ == "__main__":
    main()
