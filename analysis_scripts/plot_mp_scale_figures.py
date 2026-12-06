#!/usr/bin/env python3
"""
Generate MP Scale Analysis Figures: Confusion matrices and 95% confidence intervals

Similar to fig3_confusion_ci_loo.py but adapted for Materials Project database-scale evaluation.

Usage:
    python analysis_scripts/plot_mp_scale_figures.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --out output_data/mp_scale_figures
    python analysis_scripts/plot_mp_scale_figures.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --ehull 0.001 --out output_data/mp_stable_figures
"""
import os
import argparse
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
from math import sqrt

PROJECT_ROOT = Path(__file__).resolve().parents[1]

# Styling
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
    'axes.linewidth': 0.8
})
INK = '#1a1a1a'
GREEN = '#2e8b57'
BLUE = '#0072B2'
ORANGE = '#E69F00'
GREY = '#7F7F7F'
RED = '#D55E00'


def load_mp_results(csv_path, ehull_threshold=None):
    """Load MP evaluation results and compute confusion matrices."""
    df = pd.read_csv(csv_path)
    
    # Filter by energy hull if specified
    if ehull_threshold is not None:
        df = df[df['energy_above_hull'] <= ehull_threshold]
    
    # ICSD positive labels (ground truth)
    icsd_positive = df['icsd_positive'].astype(bool).values
    n_positive = icsd_positive.sum()
    n_negative = len(icsd_positive) - n_positive
    
    # Define filters to analyze
    filters = [
        ('pass_R1', 'R1 Stoichiometry'),
        ('pass_R2', 'R2 Ionic Radii'),
        ('pass_R3', 'R3 Electronegativity'),
        ('pass_R1R2R3', 'R1∩R2∩R3'),
    ]
    
    confusion_data = []
    for col, name in filters:
        if col not in df.columns:
            print(f"Warning: {col} not found in CSV, skipping {name}")
            continue
        
        # Get predictions (handle NaN as not evaluated)
        predictions = df[col].values
        
        # Only evaluate rows where filter was applied (not NaN/empty)
        evaluated_mask = pd.notna(df[col]) & (df[col] != '')
        
        if evaluated_mask.sum() == 0:
            print(f"Warning: No evaluated compounds for {name}")
            continue
        
        # Subset to evaluated compounds
        preds_eval = predictions[evaluated_mask].astype(bool)
        truth_eval = icsd_positive[evaluated_mask]
        
        # Compute confusion matrix
        tp = int(np.sum(preds_eval & truth_eval))
        fp = int(np.sum(preds_eval & ~truth_eval))
        fn = int(np.sum(~preds_eval & truth_eval))
        tn = int(np.sum(~preds_eval & ~truth_eval))
        
        n_eval = len(preds_eval)
        n_pos_eval = truth_eval.sum()
        
        confusion_data.append({
            'name': name,
            'tp': tp, 'fp': fp, 'fn': fn, 'tn': tn,
            'n_evaluated': n_eval,
            'n_positive_eval': n_pos_eval
        })
    
    return confusion_data, df, n_positive, n_negative


def wilson_ci(k, n, z=1.96):
    """Wilson score confidence interval for binomial proportion."""
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0, c - h), min(1, c + h))


def bootstrap_f1_ci(tp, fp, fn, tn, n_boot=10000, seed=0):
    """Bootstrap 95% CI for F1 score."""
    rng = np.random.default_rng(seed)
    
    # For large datasets, use normal approximation instead of full bootstrap
    n_total = tp + fp + fn + tn
    if n_total > 10000:
        # Use normal approximation for efficiency
        precision = tp / (tp + fp) if (tp + fp) > 0 else 0
        recall = tp / (tp + fn) if (tp + fn) > 0 else 0
        f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0
        
        # Approximate SE for F1
        if f1 > 0:
            se_f1 = f1 * sqrt((1 - precision) / (tp + fp) + (1 - recall) / (tp + fn))
            return (max(0, f1 - 1.96 * se_f1), min(1, f1 + 1.96 * se_f1))
        else:
            return (0.0, 0.0)
    
    # Full bootstrap for smaller datasets
    labels = [(1, 1)] * tp + [(1, 0)] * fp + [(0, 1)] * fn + [(0, 0)] * tn
    labels = np.array(labels)
    n = len(labels)
    
    f1_samples = []
    for _ in range(n_boot):
        sample = labels[rng.integers(0, n, n)]
        tp_ = np.sum((sample[:, 0] == 1) & (sample[:, 1] == 1))
        fp_ = np.sum((sample[:, 0] == 1) & (sample[:, 1] == 0))
        fn_ = np.sum((sample[:, 0] == 0) & (sample[:, 1] == 1))
        
        p = tp_ / (tp_ + fp_) if (tp_ + fp_) > 0 else 0
        r = tp_ / (tp_ + fn_) if (tp_ + fn_) > 0 else 0
        f1 = 2 * p * r / (p + r) if (p + r) > 0 else 0
        f1_samples.append(f1)
    
    return np.percentile(f1_samples, [2.5, 97.5])


def compute_ci_data(confusion_data):
    """Compute 95% CIs for precision, recall, and F1."""
    ci_data = {}
    
    for item in confusion_data:
        name = item['name']
        tp, fp, fn, tn = item['tp'], item['fp'], item['fn'], item['tn']
        
        # Point estimates
        precision = tp / (tp + fp) if (tp + fp) > 0 else 0
        recall = tp / (tp + fn) if (tp + fn) > 0 else 0
        f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0
        
        # Confidence intervals
        p_low, p_high = wilson_ci(tp, tp + fp)
        r_low, r_high = wilson_ci(tp, tp + fn)
        f1_low, f1_high = bootstrap_f1_ci(tp, fp, fn, tn)
        
        ci_data[name] = {
            'P': (precision, p_low, p_high),
            'R': (recall, r_low, r_high),
            'F': (f1, f1_low, f1_high),
            'n_eval': item['n_evaluated']
        }
    
    return ci_data


def plot_confusion_matrix(ax, title, tp, fp, fn, tn, max_val=None):
    """Plot a single confusion matrix heatmap."""
    M = np.array([[tp, fp], [fn, tn]])
    
    if max_val is None:
        max_val = M.max()
    
    ax.imshow(M, cmap='Greens', vmin=0, vmax=max_val, aspect='auto')
    
    # Add text annotations
    for (r, c), v in np.ndenumerate(M):
        # Format large numbers with commas
        text = f'{int(v):,}' if v >= 1000 else str(int(v))
        ax.text(c, r, text, ha='center', va='center', fontsize=8,
                color='white' if v > max_val / 2 else INK, fontweight='bold')
    
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Actual:\nICSDs+', 'Actual:\nICSDs−'], fontsize=6.5)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(['Predicted:\nPass', 'Predicted:\nReject'], fontsize=6.5)
    ax.set_title(title, fontsize=8, fontweight='bold', pad=4)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def create_figure(confusion_data, ci_data, n_positive, n_negative, ehull_note=""):
    """Create the full figure with confusion matrices and CI forest plot."""
    n_total = n_positive + n_negative
    base_rate = n_positive / n_total
    
    # Create figure
    fig = plt.figure(figsize=(180 / 25.4, 180 / 25.4))
    outer = gs.GridSpec(2, 1, height_ratios=[1, 1.2], hspace=0.08, figure=fig)
    top = gs.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[0], hspace=0.45, wspace=0.35)
    
    # Plot confusion matrices (2x2 grid for 4 filters)
    for i, item in enumerate(confusion_data):
        if i >= 4:  # Limit to 2x2 grid
            break
        ax = fig.add_subplot(top[i // 2, i % 2])
        max_val = max(item['tn'], n_negative)  # Scale to largest value (TN or total negatives)
        plot_confusion_matrix(ax, item['name'], item['tp'], item['fp'], 
                            item['fn'], item['tn'], max_val=max_val)
    
    fig.text(0.5, 0.505,
             f'n = {n_total:,} ({n_positive:,} ICSD+, {n_negative:,} ICSD−){ehull_note}',
             ha='center', fontsize=7, color=GREY)
    
    # Forest plot with CIs
    axf = fig.add_subplot(outer[1])
    ci_order = [item['name'] for item in confusion_data]
    
    y = np.arange(len(ci_order))[::-1]
    
    for i, name in enumerate(ci_order):
        if name not in ci_data:
            continue
        p = ci_data[name]['P']
        r = ci_data[name]['R']
        f = ci_data[name]['F']
        
        # Plot precision and F1 with offsets
        axf.errorbar(p[0], y[i] + 0.15, xerr=[[p[0] - p[1]], [p[2] - p[0]]],
                     fmt='o', color=BLUE, ms=5.5, capsize=3, lw=1.3, zorder=3)
        axf.errorbar(r[0], y[i], xerr=[[r[0] - r[1]], [r[2] - r[0]]],
                     fmt='^', color=ORANGE, ms=5.5, capsize=3, lw=1.3, zorder=3)
        axf.errorbar(f[0], y[i] - 0.15, xerr=[[f[0] - f[1]], [f[2] - f[0]]],
                     fmt='s', color=GREEN, ms=5.5, capsize=3, lw=1.3, zorder=3)
    
    # Baseline references
    baseline_precision = base_rate
    baseline_recall = 1.0
    baseline_f1 = 2 * baseline_precision * baseline_recall / (baseline_precision + baseline_recall)
    
    axf.axvline(baseline_precision, ls=':', c=GREY, lw=1.2, alpha=0.7)
    axf.text(baseline_precision + 0.02, len(ci_order) - 0.4, 
             f'baseline\nP={baseline_precision:.3f}',
             fontsize=6, color=GREY, ha='left', va='center')
    axf.axvline(baseline_f1, ls='--', c=GREY, lw=1.2, alpha=0.7)
    axf.text(baseline_f1 + 0.02, len(ci_order) - 1.1, 
             f'baseline\nF1={baseline_f1:.3f}',
             fontsize=6, color=GREY, ha='left', va='center')
    
    axf.set_yticks(y)
    axf.set_yticklabels(ci_order, fontsize=7)
    axf.set_xlim(0, 1)
    axf.set_xlabel('Score (95% CI)', fontsize=8, fontweight='bold')
    axf.scatter([], [], marker='o', color=BLUE, label='Precision', s=30)
    axf.scatter([], [], marker='^', color=ORANGE, label='Recall', s=30)
    axf.scatter([], [], marker='s', color=GREEN, label='F1-score', s=30)
    axf.legend(frameon=False, fontsize=7, loc='lower right', ncol=3)
    axf.set_title('Performance Metrics with 95% Confidence Intervals',
                  loc='left', fontsize=9, fontweight='bold', pad=8)
    axf.grid(axis='x', alpha=0.3, ls=':')
    
    for s in ['top', 'right']:
        axf.spines[s].set_visible(False)
    
    # Title and caption
    fig.text(0.01, 0.98, f'Materials Project Scale Evaluation{ehull_note}',
             fontsize=10, fontweight='bold', va='top')
    fig.text(0.01, 0.515, 'Confusion Matrices: Filter Performance on MP Ternaries',
             fontsize=8.5, fontweight='bold')
    
    # Add enrichment factor annotations
    enrich_text = []
    for item in confusion_data:
        name = item['name']
        if name in ci_data:
            p = ci_data[name]['P'][0]
            ef = p / base_rate if base_rate > 0 else 0
            enrich_text.append(f"{name}: EF={ef:.2f}")
    
    fig.text(0.01, 0.01, ' · '.join(enrich_text),
             fontsize=6.5, color=GREY, style='italic')
    
    return fig


def main():
    """Main execution."""
    parser = argparse.ArgumentParser(description=__doc__, 
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--csv', required=True, help='Input CSV file (mp_eval_per_row.csv)')
    parser.add_argument('--out', default=str(PROJECT_ROOT / 'output_data' / 'mp_scale_figures'),
                        help='Output prefix for figures')
    parser.add_argument('--ehull', type=float, default=None,
                        help='Filter to E_hull <= threshold (eV/atom)')
    args = parser.parse_args()
    
    if not os.path.exists(args.csv):
        print(f"Error: CSV file not found at {args.csv}")
        return 1
    
    ehull_note = f" · E_hull ≤ {args.ehull}" if args.ehull is not None else ""
    
    print(f"Loading MP evaluation results from {args.csv}")
    if args.ehull is not None:
        print(f"Filtering to E_hull <= {args.ehull} eV/atom")
    
    confusion_data, df, n_positive, n_negative = load_mp_results(args.csv, args.ehull)
    n_total = len(df)
    
    print(f"\nLoaded {n_total:,} compounds ({n_positive:,} ICSD+, {n_negative:,} ICSD−)")
    print(f"\nComputed confusion matrices for {len(confusion_data)} filters:")
    print(f"{'Filter':<25} {'Eval':<10} {'TP':<8} {'FP':<8} {'FN':<8} {'TN':<8} {'Prec':<7} {'Recall':<7} {'F1':<7}")
    print("-" * 100)
    
    for item in confusion_data:
        tp, fp, fn, tn = item['tp'], item['fp'], item['fn'], item['tn']
        n_eval = item['n_evaluated']
        p = tp / (tp + fp) if (tp + fp) > 0 else 0
        r = tp / (tp + fn) if (tp + fn) > 0 else 0
        f1 = 2 * p * r / (p + r) if (p + r) > 0 else 0
        print(f"{item['name']:<25} {n_eval:<10,} {tp:<8,} {fp:<8,} {fn:<8,} {tn:<8,} "
              f"{p:<7.3f} {r:<7.3f} {f1:<7.3f}")
    
    print("\nComputing 95% confidence intervals...")
    ci_data = compute_ci_data(confusion_data)
    
    print("\nGenerating figure...")
    fig = create_figure(confusion_data, ci_data, n_positive, n_negative, ehull_note)
    
    # Save outputs
    pdf_path = f'{args.out}.pdf'
    png_path = f'{args.out}.png'
    
    fig.savefig(pdf_path, bbox_inches='tight', dpi=300)
    fig.savefig(png_path, dpi=300, bbox_inches='tight')
    
    print(f"\nSaved figures:")
    print(f"  {pdf_path}")
    print(f"  {png_path}")
    
    print("\nDone!")
    return 0


if __name__ == '__main__':
    exit(main())
