"""
Generate Figure 3: Confusion matrices and 95% confidence intervals for all filters
Dynamically computed from LOO results CSV file (exp41_LITmp_LOO_HR10pct.csv)

Usage:
    python fig3_confusion_ci_loo.py [INPUT_CSV] [OUTPUT_DIR]

    INPUT_CSV:   Path to LOO HR10% CSV file (default: output_data/exp41_LITmp_LOO_HR10pct.csv)
    OUTPUT_DIR:  Directory for output files (default: output_data)

Layout notes:
    All panel geometry is driven by the constants in the LAYOUT block below.
    Every text element is positioned from the axes it belongs to rather than
    from hardcoded figure coordinates, so changing figure size or the number
    of matrices will not reintroduce overlaps.
"""
import os
import sys
import argparse
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
from math import sqrt
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea
from matplotlib.patches import Rectangle

# ---------------------------------------------------------------- styling ---
FONT = 12            # single knob: all figure text is set at this size
INK = '#000000'      # all annotation text is black
GREEN = '#2e8b57'
BLUE = '#0072B2'
ORANGE = '#E69F00'
GREY = INK           # retained for API compatibility; now black
PRED_C = '#0072B2'   # colour key: predicted (row) labels
ACT_C = '#D55E00'    # colour key: actual (column) labels

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT,
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
    'axes.linewidth': 0.8
})

# ----------------------------------------------------------------- layout ---
# Figure margins (fraction of figure). Panel letters sit in the headroom
# above TOP; nothing else is drawn there.
# Panel a and panel b get independent margins: panel b needs a wide left
# margin for its filter names, panel a needs the full width for its titles.
A_TOP = 0.902
A_BOTTOM = 0.415
A_LEFT = 0.100
A_RIGHT = 0.970

B_TOP = 0.325
B_BOTTOM = 0.075
B_LEFT = 0.265
B_RIGHT = 0.988

GRID_HSPACE = 0.95    # between matrix rows: must clear x tick labels + title
GRID_WSPACE = 0.45    # between matrix columns: must clear y tick labels

N_COLS = 3            # matrix grid (3 cols needed to fit 12 pt labels)


def load_confusion_data(csv_path):
    """Load LOO results and compute confusion matrices for all filters."""
    df = pd.read_csv(csv_path)

    successes = df['is_success'].values
    n_success = int(successes.sum())
    n_failure = int(len(successes) - n_success)

    filters = [
        ('R1', 'R1 stoichiometry'),
        ('R2', 'R2 ionic radii'),
        ('R3', 'R3 electronegativity'),
        ('R4', 'R4 octahedral'),
        ('R5', 'R5 Goldschmidt'),
        ('R6', 'R6 Bartel \u03c4'),
        ('R1R2', 'R1\u2229R2'),
        ('R1R3', 'R1\u2229R3'),
        ('R2R3', 'R2\u2229R3'),
        ('R1R2R3', 'R1\u2229R2\u2229R3'),
        ('R1R2R3R4', 'R1\u2229R2\u2229R3\u2229R4'),
        ('ALL', 'All 6 filters'),
    ]

    confusion_data = []
    for fid, fname in filters:
        col = f'pass_{fid}'
        if col not in df.columns:
            print(f"Warning: {col} not found in CSV, skipping {fname}")
            continue

        passes = (df[col].values == 1)
        successes_bool = (successes == 1)

        tp = int(np.sum(passes & successes_bool))
        fp = int(np.sum(passes & ~successes_bool))
        fn = int(np.sum(~passes & successes_bool))
        tn = int(np.sum(~passes & ~successes_bool))

        confusion_data.append((fname, tp, fp, fn, tn))

    return confusion_data, n_success, n_failure


def wilson_ci(k, n, z=1.96):
    """Wilson score confidence interval for a binomial proportion."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def bootstrap_f1_ci(tp, fp, fn, tn, n_boot=20000, seed=0):
    """Bootstrap 95% CI for F1 by resampling compounds."""
    rng = np.random.default_rng(seed)
    labels = np.array([(1, 1)] * tp + [(1, 0)] * fp + [(0, 1)] * fn + [(0, 0)] * tn)
    if len(labels) == 0:
        return (np.nan, np.nan)
    n = len(labels)

    f1_samples = np.empty(n_boot)
    for b in range(n_boot):
        sample = labels[rng.integers(0, n, n)]
        tp_ = np.sum((sample[:, 0] == 1) & (sample[:, 1] == 1))
        fp_ = np.sum((sample[:, 0] == 1) & (sample[:, 1] == 0))
        fn_ = np.sum((sample[:, 0] == 0) & (sample[:, 1] == 1))
        p = tp_ / (tp_ + fp_) if (tp_ + fp_) > 0 else 0.0
        r = tp_ / (tp_ + fn_) if (tp_ + fn_) > 0 else 0.0
        f1_samples[b] = 2 * p * r / (p + r) if (p + r) > 0 else 0.0

    return tuple(np.percentile(f1_samples, [2.5, 97.5]))


def compute_ci_data(confusion_data):
    """Point estimates and 95% CIs. Undefined quantities stay NaN, not 0."""
    ci_data = {}
    for name, tp, fp, fn, tn in confusion_data:
        precision = tp / (tp + fp) if (tp + fp) > 0 else np.nan
        recall = tp / (tp + fn) if (tp + fn) > 0 else np.nan
        if np.isnan(precision) or np.isnan(recall) or (precision + recall) == 0:
            f1 = np.nan
        else:
            f1 = 2 * precision * recall / (precision + recall)

        p_low, p_high = wilson_ci(tp, tp + fp)
        r_low, r_high = wilson_ci(tp, tp + fn)
        if np.isnan(f1):
            f1_low, f1_high = np.nan, np.nan
        else:
            f1_low, f1_high = bootstrap_f1_ci(tp, fp, fn, tn)

        ci_data[name] = {
            'P': (precision, p_low, p_high),
            'R': (recall, r_low, r_high),
            'F': (f1, f1_low, f1_high),
            'counts': (tp, fp, fn, tn),
        }
    return ci_data


def plot_confusion_matrix(ax, title, tp, fp, fn, tn, max_val=31):
    """Single confusion-matrix heatmap."""
    M = np.array([[tp, fp], [fn, tn]])
    ax.imshow(M, cmap='Greens', vmin=0, vmax=max_val, aspect='auto')

    for (r, c), v in np.ndenumerate(M):
        ax.text(c, r, int(v), ha='center', va='center', fontsize=FONT,
                color='white' if v > max_val / 2 else INK, fontweight='bold')

    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Success', 'Failure'], fontsize=FONT, color=ACT_C)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(['Pass', 'Reject'], fontsize=FONT, color=PRED_C)
    ax.set_title(title, fontsize=FONT, fontweight='bold', pad=6)
    ax.tick_params(length=0, pad=2)
    for s in ax.spines.values():
        s.set_visible(False)


def create_figure(confusion_data, ci_data, n_success, n_failure):
    """Confusion-matrix grid (panel a) above a CI forest plot (panel b)."""
    display_filters = [name for name, *_ in confusion_data][:12]
    confusion_display = [c for c in confusion_data if c[0] in display_filters]

    fig = plt.figure(figsize=(180 / 25.4, 296 / 25.4))

    # Explicit margins: without these, GridSpec falls back to top=0.88 and
    # leaves a large gap under the panel-a label.
    n_rows = int(np.ceil(len(confusion_display) / N_COLS))
    top_grid = gs.GridSpec(n_rows, N_COLS, figure=fig,
                           top=A_TOP, bottom=A_BOTTOM, left=A_LEFT, right=A_RIGHT,
                           hspace=GRID_HSPACE, wspace=GRID_WSPACE)
    bot_grid = gs.GridSpec(1, 1, figure=fig,
                           top=B_TOP, bottom=B_BOTTOM, left=B_LEFT, right=B_RIGHT)

    axes_a = []
    for i, (name, tp, fp, fn, tn) in enumerate(confusion_display):
        ax = fig.add_subplot(top_grid[i // N_COLS, i % N_COLS])
        plot_confusion_matrix(ax, name, tp, fp, fn, tn, max_val=n_failure)
        axes_a.append(ax)

    # Overall figure heading, centred above everything.
    fig.text(0.5, 0.988, 'Retrospective analysis with 41 compounds',
             fontsize=FONT + 1, fontweight='bold', ha='center', va='top')

    # Panel a label, anchored just above the first row of matrices.
    a_top = max(ax.get_position().y1 for ax in axes_a)
    fig.text(0.012, a_top + 0.030,
             'a  Confusion matrix for individual and combinations of filters',
             fontsize=FONT, fontweight='bold', va='bottom')

    # Sample-size caption, anchored below the last row of matrices.
    a_bottom = min(ax.get_position().y0 for ax in axes_a)
    # One caption line: colour key for rows/columns plus the sample size.
    parts = [('Predicted', PRED_C),
             ('  \u00b7  ', INK),
             ('Actual', ACT_C),
             (f'  \u00b7  n = {n_success + n_failure} '
              f'({n_success} successes, {n_failure} failures)  \u00b7  HR = 10%', INK)]
    def swatch(colour):
        side = FONT * 0.85
        da = DrawingArea(side, side, 0, 0)
        da.add_artist(Rectangle((0, side * 0.12), side, side,
                                facecolor=colour, edgecolor='none'))
        return da

    boxes = []
    for t, c in parts:
        if t == 'Predicted':
            boxes += [swatch(PRED_C), TextArea(' ', textprops=dict(fontsize=FONT))]
        elif t == 'Actual':
            boxes += [swatch(ACT_C), TextArea(' ', textprops=dict(fontsize=FONT))]
        boxes.append(TextArea(t, textprops=dict(color=c, fontsize=FONT)))
    fig.add_artist(AnchoredOffsetbox(
        loc='upper center', child=HPacker(children=boxes, align='baseline', pad=0, sep=0),
        pad=0, frameon=False,
        bbox_to_anchor=(0.5, a_bottom - 0.014), bbox_transform=fig.transFigure))

    # ------------------------------------------------------------ panel b ---
    axf = fig.add_subplot(bot_grid[0])
    ci_order = ['R1 stoichiometry', 'R2 ionic radii', 'R3 electronegativity',
                'R1\u2229R2', 'R1\u2229R3', 'R2\u2229R3', 'R1\u2229R2\u2229R3']
    ci_order = [f for f in ci_order if f in ci_data]

    y = np.arange(len(ci_order))[::-1]

    for i, name in enumerate(ci_order):
        p = ci_data[name]['P']
        f = ci_data[name]['F']
        if not np.isnan(p[0]):
            axf.errorbar(p[0], y[i] + 0.16, xerr=[[p[0] - p[1]], [p[2] - p[0]]],
                         fmt='o', color=BLUE, ms=4.5, capsize=2.5, lw=1.2, zorder=3)
        if not np.isnan(f[0]):
            axf.errorbar(f[0], y[i] - 0.16, xerr=[[f[0] - f[1]], [f[2] - f[0]]],
                         fmt='s', color=GREEN, ms=4.5, capsize=2.5, lw=1.2, zorder=3)

    baseline_precision = n_success / (n_success + n_failure)
    baseline_f1 = 2 * baseline_precision / (baseline_precision + 1.0)

    axf.set_ylim(-0.75, len(ci_order) + 0.15)
    axf.set_xlim(0, 1)
    LABEL_Y = 2.15   # rotated labels sit over the lower-middle rows

    for xval, label, style in [
            (baseline_precision, f'naive precision {baseline_precision:.2f}', ':'),
            (baseline_f1, f'naive F1 {baseline_f1:.2f}', '--')]:
        axf.axvline(xval, ls=style, c=GREY, lw=1, zorder=1)
        # Rotated 90 deg CCW so each label runs parallel to its own rule,
        # on a white box so it stays legible where it crosses error bars.
        axf.text(xval, LABEL_Y, label, fontsize=FONT, color=GREY,
                 rotation=90, rotation_mode='anchor',
                 ha='left', va='center', zorder=6,
                 bbox=dict(facecolor='white', edgecolor='none',
                           boxstyle='square,pad=0.20'))

    axf.set_yticks(y)
    axf.set_yticklabels(ci_order, fontsize=FONT)
    axf.set_xlabel('Score (95% CI)', fontsize=FONT)
    axf.tick_params(axis='both', labelsize=FONT)

    # Legend below the axis: inside the axes it collides with the bottom row.
    axf.scatter([], [], marker='o', color=BLUE, label='Precision')
    axf.scatter([], [], marker='s', color=GREEN, label='F1-score')
    # Legend inside the axes, top-right: the only region free of error bars.
    axf.legend(frameon=False, fontsize=FONT, loc='upper right',
               bbox_to_anchor=(1.0, 1.02), ncol=1, handletextpad=0.4)

    # Left-aligned to the figure edge (not the axes) so it lines up with 'a'.
    b_top = axf.get_position().y1
    fig.text(0.012, b_top + 0.012,
             'b  Metrics with 95% confidence intervals (LOO)',
             fontsize=FONT, fontweight='bold', va='bottom')

    for s in ['top', 'right']:
        axf.spines[s].set_visible(False)

    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input_csv', nargs='?',
                        default=str(PROJECT_ROOT / 'output_data' / 'exp41_LITmp_LOO_HR10pct.csv'),
                        help='Path to LOO HR10%% CSV file')
    parser.add_argument('output_dir', nargs='?', default=str(PROJECT_ROOT / 'output_data'),
                        help='Directory for output files')
    args = parser.parse_args()

    if not os.path.exists(args.input_csv):
        print(f"Error: LOO results file not found at {args.input_csv}")
        print("Please run run_experimental.py first to generate the results.")
        return 1

    print(f"Loading LOO results from {args.input_csv}")
    confusion_data, n_success, n_failure = load_confusion_data(args.input_csv)

    print(f"\nComputed confusion matrices for {len(confusion_data)} filters:")
    print(f"{'Filter':<25} {'TP':<4} {'FP':<4} {'FN':<4} {'TN':<4} "
          f"{'Prec':<7} {'Recall':<7} {'F1':<7}")
    print("-" * 75)
    for name, tp, fp, fn, tn in confusion_data:
        p = tp / (tp + fp) if (tp + fp) > 0 else float('nan')
        r = tp / (tp + fn) if (tp + fn) > 0 else float('nan')
        f1 = 2 * p * r / (p + r) if (p + r) > 0 else float('nan')
        print(f"{name:<25} {tp:<4} {fp:<4} {fn:<4} {tn:<4} "
              f"{p:<7.3f} {r:<7.3f} {f1:<7.3f}")

    print("\nComputing 95% confidence intervals...")
    ci_data = compute_ci_data(confusion_data)

    print("Generating figure...")
    fig = create_figure(confusion_data, ci_data, n_success, n_failure)

    os.makedirs(args.output_dir, exist_ok=True)
    pdf_path = os.path.join(args.output_dir, 'Figure3_confusion_CI_LOO.pdf')
    png_path = os.path.join(args.output_dir, 'Figure3_confusion_CI_LOO.png')

    # No bbox_inches='tight': margins are set explicitly above, and cropping
    # would silently undo them.
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=300)

    print(f"\nSaved figures:\n  {pdf_path}\n  {png_path}")

    csv_path = os.path.join(args.output_dir, 'confidence_intervals_LOO.csv')
    with open(csv_path, 'w', encoding='utf-8') as f:
        f.write("Filter,TP,FP,FN,TN,Precision,P_lower,P_upper,"
                "Recall,R_lower,R_upper,F1,F1_lower,F1_upper\n")
        for name, tp, fp, fn, tn in confusion_data:
            d = ci_data[name]
            p, r, f1 = d['P'], d['R'], d['F']
            f.write(f"{name},{tp},{fp},{fn},{tn},"
                    f"{p[0]:.4f},{p[1]:.4f},{p[2]:.4f},"
                    f"{r[0]:.4f},{r[1]:.4f},{r[2]:.4f},"
                    f"{f1[0]:.4f},{f1[1]:.4f},{f1[2]:.4f}\n")

    print(f"  {csv_path}\nDone!")
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
