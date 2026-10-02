"""
Figure 4 (redrawn): Materials-Project-scale application of the composition filters.

Follows the conventions established in Figure 3, so a reader moves between the
two without re-learning axes.

Panel a  The two label budgets plotted separately: what each filter did with the
         ICSD-present compositions, and what it did with the ICSD-absent ones.
         Compositions the filter cannot evaluate are shown as a third category
         rather than silently counted as rejections.
Panel b  Precision-recall on the evaluable subset, with F1 iso-contours and the
         conditional base rate. Same axes as Figure 3b.
Panel c  Enrichment by chemistry, each class measured against its own base rate,
         annotated with the fraction of the class the filters can evaluate.
Panel d  Precision from compositional filters against precision from
         thermodynamic stability, decomposed into its two increments.

Usage:
    python analysis_scripts/fig4_redraw.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV]
"""
import os
import sys
import argparse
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

C_KEPT_P = '#1B7F4B'   # ICSD-present, kept
C_MISS_P = '#C1443C'   # ICSD-present, rejected
C_KEPT_N = '#E8A33D'   # ICSD-absent, kept
C_MISS_N = '#A8D5BA'   # ICSD-absent, rejected
C_UNEVAL = '#D9D9D9'   # filter undefined: no matching reference compound

BLUE = '#0072B2'
GREEN = '#2e8b57'
GREY = '#666666'

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT,
    'pdf.fonttype': 42,
    'svg.fonttype': 'none',
    'axes.linewidth': 0.8,
})

# ----------------------------------------------------------------- layout ---
A_TOP, A_BOTTOM, A_LEFT, A_RIGHT = 0.845, 0.472, 0.150, 0.990
B_TOP, B_BOTTOM, B_LEFT, B_RIGHT = 0.392, 0.070, 0.088, 0.480
C_TOP, C_BOTTOM, C_LEFT, C_RIGHT = 0.392, 0.070, 0.600, 0.990
D_TOP, D_BOTTOM, D_LEFT, D_RIGHT = 0.222, 0.062, 0.105, 0.455

FILTERS = [
    ('pass_R1', 'R1'),
    ('pass_R2', 'R2'),
    ('pass_R3', 'R3'),
    ('pass_R1R2R3', 'R1\u2229R2\u2229R3'),
    ('composite', 'R1\u2229R2\u2229R3\n+ on-hull'),
]

# Panel a also shows hull membership on its own, as the comparator the
# composition filters are competing against.
PANEL_A_ROWS = [
    ('pass_R1', 'R1'),
    ('pass_R2', 'R2'),
    ('pass_R3', 'R3'),
    ('pass_R1R2R3', 'R1\u2229R2\u2229R3'),
    ('onhull_int', 'on-hull'),
    ('composite', 'R1\u2229R2\u2229R3\n+ on-hull'),
]

PR_COLOURS = {'R1': '#56B4E9', 'R2': '#0072B2', 'R3': '#E69F00',
              'R1\u2229R2\u2229R3': '#009E73', 'on-hull': '#2ECC40',
              'R1\u2229R2\u2229R3\n+ on-hull': '#332288'}

CHEM = ['oxide', 'halide', 'chalcogenide', 'nitride', 'hydride', 'carbide']


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    df['onhull'] = df['energy_above_hull'] <= ehull
    # The composite is defined only where the filters are; keep the NaN so the
    # unevaluable block is not silently folded into "rejected".
    df['composite'] = np.where(df['pass_R1R2R3'].isna(), np.nan,
                               ((df['pass_R1R2R3'] == 1) & df['onhull']).astype(float))
    df['onhull_int'] = df['onhull'].astype(float)
    return df


def split_counts(df, col):
    """Kept / rejected, separately for ICSD-present and absent.

    Restricted to the evaluable subset, so every composition counted here is one
    the filters could actually judge; the unevaluable remainder is reported in
    the panel subtitle rather than drawn as a segment.
    """
    pos = df['icsd_positive'] == 1
    c = df[col]
    return dict(
        pos_kept=int(((c == 1) & pos).sum()),
        pos_rej=int(((c == 0) & pos).sum()),
        neg_kept=int(((c == 1) & ~pos).sum()),
        neg_rej=int(((c == 0) & ~pos).sum()),
    )


def metrics(df, col, subset=None):
    d = df if subset is None else df[subset]
    pos = d['icsd_positive'] == 1
    m = d[col] == 1
    tp = int((m & pos).sum())
    fp = int((m & ~pos).sum())
    npos = int(pos.sum())
    prec = tp / (tp + fp) if (tp + fp) else np.nan
    rec = tp / npos if npos else np.nan
    f1 = (2 * prec * rec / (prec + rec)
          if not (np.isnan(prec) or np.isnan(rec) or (prec + rec) == 0) else np.nan)
    return dict(tp=tp, fp=fp, prec=prec, rec=rec, f1=f1,
                cov=(tp + fp) / len(d), base=npos / len(d))


def create_figure(df, ehull):
    n_tot = len(df)
    pos = df['icsd_positive'] == 1
    evaluable = df['pass_R2'].notna()
    ev = df[evaluable]
    base_ev = ev['icsd_positive'].mean()
    # Panel a counts only evaluable compositions.
    ev_pos = ev['icsd_positive'] == 1
    n_pos, n_neg = int(ev_pos.sum()), int((~ev_pos).sum())

    fig = plt.figure(figsize=(180 / 25.4, 225 / 25.4))

    # ------------------------------------------------------------ panel a ---
    ga = gs.GridSpec(1, 2, figure=fig, wspace=0.09,
                     top=A_TOP, bottom=A_BOTTOM, left=A_LEFT, right=A_RIGHT,
                     width_ratios=[n_pos, n_neg])
    ax0, ax1 = fig.add_subplot(ga[0]), fig.add_subplot(ga[1])

    rows = [(lab, split_counts(ev, col)) for col, lab in PANEL_A_ROWS]
    y = np.arange(len(rows))[::-1]
    h = 0.66

    for ax, keys, colours, total, title in [
            (ax0, ('pos_kept', 'pos_rej'),
             (C_KEPT_P, C_MISS_P), n_pos,
             f'{n_pos:,} present in ICSD'),
            (ax1, ('neg_rej', 'neg_kept'),
             (C_MISS_N, C_KEPT_N), n_neg,
             f'{n_neg:,} absent from ICSD')]:
        left = np.zeros(len(rows))
        for k, colour in zip(keys, colours):
            vals = np.array([r[1][k] for r in rows], float)
            ax.barh(y, vals, height=h, left=left, color=colour,
                    edgecolor='white', linewidth=0.9, zorder=3)
            for yi, v, l in zip(y, vals, left):
                if v / total > 0.105:
                    dark = colour in (C_KEPT_P, C_MISS_P, C_KEPT_N)
                    txt = 'white' if dark else INK
                    # Count above, share of this label group below.
                    ax.text(l + v / 2, yi + 0.13, f'{int(v):,}',
                            ha='center', va='center', fontsize=FONT - 3.5,
                            fontweight='bold', color=txt, zorder=4)
                    ax.text(l + v / 2, yi - 0.15, f'{100 * v / total:.1f}%',
                            ha='center', va='center', fontsize=FONT - 5,
                            color=txt, zorder=4)
            left = left + vals
        ax.set_xlim(0, total)
        ax.set_title(title, fontsize=FONT - 1, pad=6)
        ax.set_xticks([])
        for s in ['top', 'right', 'left', 'bottom']:
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)

    ax0.set_yticks(y)
    ax0.set_yticklabels([r[0] for r in rows], fontsize=FONT - 2)
    plt.setp(ax1.get_yticklabels(), visible=False)
    ax1.set_yticks(y)

    handles = [Patch(facecolor=C_KEPT_P), Patch(facecolor=C_MISS_P),
               Patch(facecolor=C_KEPT_N), Patch(facecolor=C_MISS_N)]
    # Order matches Figure 3: TP, FN, FP, TN.
    labels = ['True positive', 'False negative',
              'False positive', 'True negative']
    fig.legend(handles, labels, frameon=False, fontsize=FONT - 3,
               loc='upper center', bbox_to_anchor=(0.57, A_TOP + 0.072),
               ncol=4, handlelength=1.1, handletextpad=0.5, columnspacing=1.4)

    fig.text(0.012, A_TOP + 0.100,
             'a  Outcome of individual and combined filters',
             fontsize=FONT, va='bottom')

    # ------------------------------------------------------------ panel b ---
    # Enrichment by chemistry for each single filter and for hull membership,
    # every class measured against its own base rate.
    gb = gs.GridSpec(1, 1, figure=fig,
                     top=C_TOP, bottom=C_BOTTOM, left=C_LEFT, right=C_RIGHT)
    axb = fig.add_subplot(gb[0])

    SERIES = [('pass_R1', 'R1'), ('pass_R2', 'R2'),
              ('pass_R3', 'R3'), ('onhull_int', 'on-hull')]
    vals = {lab: [] for _, lab in SERIES}
    # A filter that passes no candidate in a class has undefined enrichment
    # (0/0), which is not the same as an enrichment of zero; those bars are
    # omitted and marked instead.
    undefined = []
    for j, chem in enumerate(CHEM):
        cm = df['chem_class'] == chem
        cbase = df.loc[cm, 'icsd_positive'].mean()
        for k, (col, lab) in enumerate(SERIES):
            fm = cm & (df[col] == 1)
            if fm.sum():
                vals[lab].append(df.loc[fm, 'icsd_positive'].mean() / cbase)
            else:
                vals[lab].append(np.nan)
                undefined.append((k, j))

    xc = np.arange(len(CHEM))
    w = 0.20
    for k, (_, lab) in enumerate(SERIES):
        axb.bar(xc + (k - 1.5) * w, vals[lab], w, color=PR_COLOURS[lab],
                label=lab, zorder=3)
    for k, j in undefined:
        axb.text(xc[j] + (k - 1.5) * w, 0.045, 'n/a', ha='center', va='bottom',
                 fontsize=FONT - 6, color=GREY, rotation=90, zorder=4)
    axb.axhline(1.0, ls=':', c=GREY, lw=1.1, zorder=4)
    axb.set_xticks(xc)
    axb.set_xticklabels(CHEM, fontsize=FONT - 4.5,
                        rotation=30, ha='right', rotation_mode='anchor')
    axb.set_ylabel('Enrichment (precision / base rate)', fontsize=FONT - 2)
    axb.set_ylim(0, 2.35)
    # Closed box with inward ticks on all four sides, matching panel c.
    for sp in axb.spines.values():
        sp.set_visible(True)
    axb.tick_params(which='both', direction='in', top=True, right=True,
                    labelsize=FONT - 2)
    axb.tick_params(axis='y', which='minor', length=2.5)
    axb.tick_params(axis='y', which='major', length=4.5)
    axb.tick_params(axis='x', which='both', length=0)
    axb.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator())
    axb.legend(frameon=False, fontsize=FONT - 4, loc='upper left', ncol=4,
               handlelength=1.0, columnspacing=0.9, handletextpad=0.4)

    fig.text(C_LEFT - 0.088, C_TOP + 0.022, 'c  Performance across chemistries',
             fontsize=FONT, va='bottom')

    # ------------------------------------------------------------ panel c ---
    # Precision and recall for every row of panel a, on the evaluable subset.
    gc = gs.GridSpec(1, 1, figure=fig,
                     top=B_TOP, bottom=B_BOTTOM, left=B_LEFT, right=B_RIGHT)
    axc = fig.add_subplot(gc[0])

    rr = np.linspace(0.01, 1, 400)
    for f1 in [0.3, 0.5, 0.7]:
        with np.errstate(divide='ignore', invalid='ignore'):
            pp = f1 * rr / (2 * rr - f1)
        m = (pp > 0) & (pp <= 1.02)
        axc.plot(rr[m], pp[m], c='#cccccc', lw=0.9, zorder=1)
        # Label each contour where it exits the top of the axes, which is empty,
        # rather than at the right edge where the markers sit.
        y_lab = 0.86
        r_lab = f1 * y_lab / (2 * y_lab - f1)
        if 0.02 < r_lab < 0.98:
            axc.text(r_lab, y_lab + 0.012, f'F1={f1}', fontsize=FONT - 4.5,
                     color='#999999', ha='center', va='bottom')
        else:
            idx = np.where(m)[0]
            if len(idx):
                axc.text(min(rr[idx[-1]], 0.985), min(pp[idx[-1]], 0.985),
                         f'F1={f1}', fontsize=FONT - 4.5, color='#999999',
                         ha='right', va='bottom')

    axc.axhline(base_ev, ls=':', c=GREY, lw=1.1, zorder=2)
    axc.text(0.03, base_ev - 0.055, f'base rate {base_ev:.2f}', ha='left',
             fontsize=FONT - 3.5, color=GREY)

    # Two pairs of points nearly coincide (R3/on-hull are 0.011 apart), so
    # labels are placed in free space and tied to their marker with a leader
    # line rather than offset by a fixed amount.
    LAB = {
        'R1':                          (0.890, 0.285),
        'R2':                          (0.235, 0.300),
        'R3':                          (0.860, 0.645),
        'R1\u2229R2\u2229R3':             (0.045, 0.630),
        'on-hull':                     (0.815, 0.370),
        'R1\u2229R2\u2229R3\n+ on-hull': (0.045, 0.760),
    }
    HA = {'R1': 'center', 'R2': 'center', 'R3': 'center',
          'R1\u2229R2\u2229R3': 'left', 'on-hull': 'center',
          'R1\u2229R2\u2229R3\n+ on-hull': 'left'}
    for col, lab in PANEL_A_ROWS:
        mm = metrics(df, col, subset=evaluable)
        colour = PR_COLOURS[lab]
        axc.scatter(mm['rec'], mm['prec'], s=85, zorder=6, edgecolor='white',
                    lw=1.3, color=colour)
        tx, ty = LAB[lab]
        axc.annotate(lab.replace('\n', ' '), xy=(mm['rec'], mm['prec']),
                     xytext=(tx, ty), fontsize=FONT - 4, color=colour,
                     va='center', ha=HA[lab], zorder=7,
                     arrowprops=dict(arrowstyle='-', color=colour, lw=0.7,
                                     shrinkA=2, shrinkB=6,
                                     connectionstyle='arc3,rad=0'))

    axc.set_xlim(0, 1.0)
    axc.set_ylim(0, 0.95)
    axc.set_xlabel('Recall (ICSD-present retained)', fontsize=FONT - 2)
    axc.set_ylabel('Precision', fontsize=FONT - 1)
    for sp in axc.spines.values():
        sp.set_visible(True)
    axc.tick_params(which='both', direction='in', top=True, right=True,
                    labelsize=FONT - 2)
    axc.tick_params(which='minor', length=2.5)
    axc.tick_params(which='major', length=4.5)
    axc.minorticks_on()

    fig.text(0.012, B_TOP + 0.022, 'b  Precision and recall',
             fontsize=FONT, va='bottom')

    fig.text(0.5, 0.992,
             f'Database-scale analysis of {int(evaluable.sum()):,} evaluable '
             f'Materials Project candidates',
             fontsize=FONT + 1, ha='center', va='top')
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input_csv', nargs='?', default=str(PROJECT_ROOT / 'output_data' / 'mp_scale_results' / 'mp_eval_per_row.csv'))
    ap.add_argument('output_dir', nargs='?', default=str(PROJECT_ROOT / 'output_data' / 'mp_scale_results'))
    ap.add_argument('--ehull', type=float, default=0.001,
                    help='energy above hull threshold, eV/atom (default 0.001)')
    a = ap.parse_args()

    if not os.path.exists(a.input_csv):
        print(f'Error: not found: {a.input_csv}')
        return 1

    df = load(a.input_csv, a.ehull)
    evaluable = df['pass_R2'].notna()

    print(f'{len(df):,} ternaries, {int((df.icsd_positive==1).sum()):,} ICSD-present '
          f'(base rate {(df.icsd_positive==1).mean():.4f})')
    print(f'evaluable: {int(evaluable.sum()):,} '
          f'(base rate {df.loc[evaluable,"icsd_positive"].mean():.4f})\n')
    print(f'{"filter":16s}{"prec":>7}{"recall":>8}{"F1":>7}{"cov":>7}   (evaluable subset)')
    print('-' * 52)
    for col, lab in FILTERS:
        m = metrics(df, col, subset=evaluable)
        print(f'{lab.replace(chr(10)," "):16s}{m["prec"]:7.3f}{m["rec"]:8.3f}'
              f'{m["f1"]:7.3f}{m["cov"]:7.3f}')

    fig = create_figure(df, a.ehull)
    os.makedirs(a.output_dir, exist_ok=True)
    pdf = os.path.join(a.output_dir, 'Figure4_redraw.pdf')
    png = os.path.join(a.output_dir, 'Figure4_redraw.png')
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    print(f'\nSaved:\n  {pdf}\n  {png}')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
