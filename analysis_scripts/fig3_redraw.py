"""
Figure 3 (redrawn): retrospective analysis on the 41-compound campaign.

Panel a  Outcome of each filter, split by what actually happened. The 10
         successes and the 31 failures are plotted as separate budgets so that
         true negatives cannot be visually added to true positives. Rows are
         sorted by true positives, and filters with identical confusion
         matrices are collapsed into a single row.

Panel b  Precision-recall. Grey curves are F1 iso-contours; the dotted line is
         the base rate (precision expected from random selection). Filters that
         pass no candidates have undefined precision and are omitted.

Usage:
    python analysis_scripts/fig3_redraw.py [INPUT_CSV] [OUTPUT_DIR]
"""
import os
import sys
import argparse
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
from matplotlib.patches import Patch
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------- styling ---
FONT = 12
INK = '#000000'

C_TP = '#1B7F4B'   # kept, succeeded
C_FN = '#C1443C'   # discarded, succeeded  (the costly error)
C_TN = '#A8D5BA'   # discarded, failed
C_FP = '#E8A33D'   # kept, failed          (the cheap error)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT,
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
    'axes.linewidth': 0.8,
})

# ----------------------------------------------------------------- layout ---
A_TOP, A_BOTTOM, A_LEFT, A_RIGHT = 0.845, 0.628, 0.292, 0.985
B_TOP, B_BOTTOM, B_LEFT, B_RIGHT = 0.455, 0.105, 0.085, 0.450
# Panel c (grid). G_ prefix avoids confusion with the C_TP/C_FN colours above.
G_TOP, G_BOTTOM, G_LEFT, G_RIGHT = 0.455, 0.105, 0.620, 0.985

# Rows are labelled by filter code; 'All 6 filters' is written out as the
# explicit intersection so the row label is self-describing.
ALIAS = {'All 6 filters': 'R1\u2229R2\u2229R3\u2229R4\u2229R5\u2229R6'}

FILTERS = [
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

# Fixed colour per filter code so panel b stays stable if row order changes.
# R4 is red because it is the one filter that falls below the base rate.
PR_COLOURS = {
    'R1': '#56B4E9', 'R2': '#0072B2', 'R3': '#0072B2',
    'R2\u2229R3': '#009E73', 'R1\u2229R2\u2229R3': '#009E73',
    'R1\u2229R2\u2229R3\u2229R4': '#332288',
    'R4': '#CC3311', 'R5': '#AA4499', 'R6': '#888888',
}
PR_DEFAULT = '#555555'


def load_confusion_data(csv_path):
    """Return [(name, tp, fp, fn, tn), ...] plus class totals."""
    df = pd.read_csv(csv_path)
    successes = df['is_success'].values
    n_success = int(successes.sum())
    n_failure = int(len(successes) - n_success)

    out = []
    for fid, fname in FILTERS:
        col = f'pass_{fid}'
        if col not in df.columns:
            print(f"Warning: {col} not found, skipping {fname}")
            continue
        p = (df[col].values == 1)
        s = (successes == 1)
        out.append((fname,
                    int(np.sum(p & s)),
                    int(np.sum(p & ~s)),
                    int(np.sum(~p & s)),
                    int(np.sum(~p & ~s))))

    # Per-compound outcomes for the successes only, used by panel c.
    succ = df[df['is_success'] == 1].copy()
    # Prefer an explicit chemical-formula column; fall back only if absent.
    for cand in ('composition', 'compound', 'formula'):
        if cand in succ.columns:
            name_col = cand
            break
    else:
        name_col = succ.columns[0]
    single = [(fid, fname) for fid, fname in FILTERS if len(fid) == 2]
    grid = pd.DataFrame(
        {fid: (succ[f'pass_{fid}'].values == 1) for fid, _ in single
         if f'pass_{fid}' in succ.columns},
        index=[subscript_formula(v) for v in succ[name_col].astype(str)])
    return out, n_success, n_failure, grid


def collapse_duplicates(confusion_data):
    """Merge filters with identical confusion matrices into one labelled row.

    Twelve filter variants produce only a handful of distinct results; showing
    each separately implies more independent findings than exist.
    """
    groups = {}
    order = []
    for name, tp, fp, fn, tn in confusion_data:
        key = (tp, fp, fn, tn)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(name)

    merged = []
    for key in order:
        names = groups[key]
        label = names[0] if len(names) == 1 else '  \u2261  '.join(names)
        merged.append((label, *key))
    return merged


def subscript_formula(text):
    """Render formula stoichiometry as Matplotlib math-text subscripts."""
    return re.sub(r'(?<=[A-Za-z)])(\d+)', r'$_{\1}$', str(text))


def shorten(label):
    """Format a collapsed row label, naming every equivalent filter.

    Filters with identical confusion matrices share a row; all members are
    listed so the equivalence is explicit rather than left to a caption. The
    first member keeps its descriptive name, the rest are given as codes.
    """
    # Bare filter codes only; the code-to-name key is given above the panel.
    # Long equivalence chains wrap onto a second line so the gutter stays narrow.
    parts = [p.strip() for p in label.split('\u2261')]
    codes = [ALIAS.get(p, p.split(' ')[0]) for p in parts]
    if len(codes) == 1:
        return codes[0]
    if len(codes) == 2 and len(' ; '.join(codes)) <= 18:
        return ' ; '.join(codes)
    half = (len(codes) + 1) // 2
    return ' ; '.join(codes[:half]) + ' ;\n' + ' ; '.join(codes[half:])


def create_figure(rows, n_success, n_failure, grid):
    rows = sorted(rows, key=lambda r: (-r[1], r[2]))
    names = [shorten(r[0]) for r in rows]
    tp = np.array([r[1] for r in rows])
    fp = np.array([r[2] for r in rows])
    fn = np.array([r[3] for r in rows])
    tn = np.array([r[4] for r in rows])

    fig = plt.figure(figsize=(180 / 25.4, 208 / 25.4))
    ga = gs.GridSpec(1, 2, figure=fig, wspace=0.10,
                     top=A_TOP, bottom=A_BOTTOM, left=A_LEFT, right=A_RIGHT,
                     width_ratios=[10, 31])
    gb = gs.GridSpec(1, 1, figure=fig,
                     top=B_TOP, bottom=B_BOTTOM, left=B_LEFT, right=B_RIGHT)

    y = np.arange(len(names))[::-1]
    h = 0.66

    # ------------------------------------------------- panel a, successes ---
    ax0 = fig.add_subplot(ga[0])
    ax0.barh(y, tp, h, color=C_TP, edgecolor='white', lw=0.8, zorder=3)
    ax0.barh(y, fn, h, left=tp, color=C_FN, edgecolor='white', lw=0.8, zorder=3)
    for yi, a, b in zip(y, tp, fn):
        if a:
            ax0.text(a / 2, yi, str(a), ha='center', va='center', color='white',
                     fontweight='bold', fontsize=FONT - 1.5, zorder=4)
        if b:
            ax0.text(a + b / 2, yi, str(b), ha='center', va='center', color='white',
                     fontweight='bold', fontsize=FONT - 1.5, zorder=4)
    ax0.set_xlim(0, n_success)
    ax0.set_title(f'The {n_success} successes', fontsize=FONT, pad=8)

    # -------------------------------------------------- panel a, failures ---
    ax1 = fig.add_subplot(ga[1], sharey=ax0)
    ax1.barh(y, tn, h, color=C_TN, edgecolor='white', lw=0.8, zorder=3)
    ax1.barh(y, fp, h, left=tn, color=C_FP, edgecolor='white', lw=0.8, zorder=3)
    for yi, a, b in zip(y, tn, fp):
        if a:
            ax1.text(a / 2, yi, str(a), ha='center', va='center', color=INK,
                     fontweight='bold', fontsize=FONT - 1.5, zorder=4)
        if b:
            ax1.text(a + b / 2, yi, str(b), ha='center', va='center', color='white',
                     fontweight='bold', fontsize=FONT - 1.5, zorder=4)
    ax1.set_xlim(0, n_failure)
    ax1.set_title(f'The {n_failure} failures', fontsize=FONT, pad=8)
    plt.setp(ax1.get_yticklabels(), visible=False)

    ax0.set_yticks(y)
    ax0.set_yticklabels(names, fontsize=FONT - 1)
    for ax in (ax0, ax1):
        ax.tick_params(length=0, labelsize=FONT - 1)
        ax.set_xlabel('Compounds', fontsize=FONT - 1)
        for s in ['top', 'right', 'left']:
            ax.spines[s].set_visible(False)

    handles = [Patch(facecolor=C_TP), Patch(facecolor=C_FN),
               Patch(facecolor=C_TN), Patch(facecolor=C_FP)]
    labels = ['True positive', 'False negative',
              'True negative', 'False positive']
    fig.legend(handles, labels, frameon=False, fontsize=FONT - 1.5,
               loc='upper center', bbox_to_anchor=(0.605, A_TOP + 0.072),
               ncol=4, handlelength=1.1, handletextpad=0.5, columnspacing=1.6)

    fig.text(0.012, A_TOP + 0.100,
             'a  Outcome of individual and combination of 6 filters',
             fontsize=FONT, va='bottom')

    # Code-to-name key, so the y-axis can carry bare codes.
    key = '  \u00b7  '.join(name for code, name in FILTERS if len(code) == 2)
    fig.text(0.5, A_TOP + 0.084, key, fontsize=FONT - 3.5, color='#444444',
             va='bottom', ha='center')

    # ------------------------------------------------------------ panel b ---
    axp = fig.add_subplot(gb[0])
    base = n_success / (n_success + n_failure)

    rr = np.linspace(0.01, 1, 400)
    for f1 in [0.3, 0.5, 0.7, 0.9]:
        with np.errstate(divide='ignore', invalid='ignore'):
            pp = f1 * rr / (2 * rr - f1)
        m = (pp > 0) & (pp <= 1.02)
        axp.plot(rr[m], pp[m], c='#cccccc', lw=0.9, zorder=1)
        idx = np.where(m)[0]
        if len(idx):
            axp.text(min(rr[idx[-1]], 0.99), min(pp[idx[-1]], 0.99), f'F1={f1}',
                     fontsize=FONT - 3, color='#999999', ha='right', va='bottom',
                     zorder=1)

    axp.axhline(base, ls=':', c='#666666', lw=1.1, zorder=2)
    axp.text(0.02, base + 0.02, f'base rate {base:.2f}',
             fontsize=FONT - 2, color='#666666', zorder=2)

    plotted = []
    for label, a, b, c, d in rows:
        rec = a / (a + c) if (a + c) else np.nan
        prec = a / (a + b) if (a + b) else np.nan
        if np.isnan(prec):
            continue
        code = label.split('\u2261')[0].strip().split(' ')[0]
        plotted.append((rec, prec, code, PR_COLOURS.get(code, PR_DEFAULT)))

    for rec, prec, label, colour in plotted:
        axp.scatter(rec, prec, s=90, color=colour, zorder=5,
                    edgecolor='white', lw=1.2)

    # Offsets tuned so labels clear each other and the F1 contour labels.
    # Each label is offset just far enough to clear its own marker, and placed
    # in the direction with the most free space, so no label sits nearer to a
    # neighbouring point than to its own.
    OFF = {
        'R1': (-0.026, 0.042, 'right'),                    # up-left: clears the axis edge
        'R2': (0.028, 0.032, 'left'),                      # up-right, away from R2nR3
        'R2\u2229R3': (-0.028, 0.032, 'right'),             # up-left, away from R2
        'R1\u2229R2\u2229R3\u2229R4': (0.0, -0.052, 'center'),  # below: long label, centred
        'R5': (0.030, 0.0, 'left'),
        'R4': (-0.030, 0.0, 'right'),                      # left, clear of the F1 label
    }
    for rec, prec, label, colour in plotted:
        dx, dy, ha = OFF.get(label, (0.030, 0.0, 'left'))
        axp.annotate(label, (rec + dx, prec + dy), fontsize=FONT - 2, color=colour,
                     va='center', ha=ha, zorder=6)

    axp.set_xlim(0, 1.04)
    axp.set_ylim(0, 1.02)
    axp.set_xlabel('Recall (successes retained)', fontsize=FONT)
    axp.set_ylabel('Precision', fontsize=FONT)
    # Closed box with inward ticks on all four sides; only the left and bottom
    # carry tick labels.
    for s in axp.spines.values():
        s.set_visible(True)
    axp.tick_params(which='both', direction='in', top=True, right=True,
                    labelsize=FONT - 1)
    axp.tick_params(which='minor', length=2.5)
    axp.tick_params(which='major', length=4.5)
    axp.minorticks_on()

    fig.text(0.012, B_TOP + 0.075, 'b  Precision and recall',
             fontsize=FONT, va='bottom')

    # ------------------------------------------------------------ panel c ---
    gc = gs.GridSpec(1, 1, figure=fig,
                     top=G_TOP, bottom=G_BOTTOM, left=G_LEFT, right=G_RIGHT)
    axc = fig.add_subplot(gc[0])

    cols = list(grid.columns)
    # Order compounds by how many filters kept them: easy cases at the top,
    # contested ones at the bottom, so the pattern of misses is legible.
    keep_count = grid.sum(axis=1)
    grid = grid.loc[keep_count.sort_values(ascending=False).index]
    comps = list(grid.index)
    M = grid.values.astype(bool)

    nrow, ncol = len(comps), len(cols)
    for j in range(ncol):
        for i in range(nrow):
            axc.add_patch(plt.Rectangle((j, nrow - 1 - i), 1, 1,
                                        facecolor=C_TP if M[i, j] else C_FN,
                                        edgecolor='white', lw=1.4))
    axc.set_xlim(0, ncol)
    axc.set_ylim(0, nrow)
    axc.set_xticks(np.arange(ncol) + 0.5)
    axc.set_xticklabels(cols, fontsize=FONT - 1)
    axc.xaxis.set_ticks_position('top')
    axc.set_yticks(np.arange(nrow) + 0.5)
    axc.set_yticklabels(comps[::-1], fontsize=FONT - 3)
    axc.tick_params(length=0)
    for sp in axc.spines.values():
        sp.set_visible(False)

    axc.set_xlabel('Filters', fontsize=FONT, labelpad=8)
    axc.xaxis.set_label_position('top')
    axc.set_ylabel('Compounds synthesized', fontsize=FONT)

    # Colours match panel a: green cells are true positives, red are false
    # negatives, so the caption names them rather than repeating the legend.
    fig.text(G_LEFT - 0.103, G_TOP + 0.075,
             'c  True positives and false negatives',
             fontsize=FONT, va='bottom')

    fig.text(0.5, 0.993,
             f'Retrospective analysis with {n_success + n_failure} compounds',
             fontsize=FONT + 1, ha='center', va='top')
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input_csv', nargs='?',
                    default=str(PROJECT_ROOT / 'output_data' / 'exp41_LITmp_LOO_HR10pct.csv'))
    ap.add_argument('output_dir', nargs='?', default=str(PROJECT_ROOT / 'output_data'))
    a = ap.parse_args()

    if not os.path.exists(a.input_csv):
        print(f"Error: not found: {a.input_csv}")
        return 1

    cd, ns, nf, grid = load_confusion_data(a.input_csv)
    print(f"{'Filter':<26}{'TP':>4}{'FP':>4}{'FN':>4}{'TN':>4}"
          f"{'Prec':>8}{'Rec':>8}{'F1':>8}")
    print('-' * 66)
    for name, tp, fp, fn, tn in cd:
        p = tp / (tp + fp) if (tp + fp) else float('nan')
        r = tp / (tp + fn) if (tp + fn) else float('nan')
        f1 = 2 * p * r / (p + r) if (p + r) else float('nan')
        print(f"{name:<26}{tp:4d}{fp:4d}{fn:4d}{tn:4d}{p:8.3f}{r:8.3f}{f1:8.3f}")

    rows = collapse_duplicates(cd)
    print(f"\n{len(cd)} filter variants collapse to {len(rows)} distinct results.")

    fig = create_figure(rows, ns, nf, grid)
    os.makedirs(a.output_dir, exist_ok=True)
    pdf = os.path.join(a.output_dir, 'Figure3_redraw.pdf')
    png = os.path.join(a.output_dir, 'Figure3_redraw.png')
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    print(f"Saved:\n  {pdf}\n  {png}")
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
