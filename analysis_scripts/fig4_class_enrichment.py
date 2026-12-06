"""
Figure 4 at chemistry-class resolution: enrichment by class with 95% intervals.

One row per chemistry class (clean and extended compounds merged), ordered by
class size, with an "All classes" row on top and alternating grey/white rows.
Each row shows enrichment (precision / the class's own base rate) for R2, R3,
on-hull and on-hull + R3 with bootstrap 95% intervals, on a log axis with
chance (1) dotted. R2 is absent where the anion has no Shannon radius.

Input is the per-row CSV of run_mp_scale_extended.py (all groups). Writes
Figure4_class_enrichment.pdf/.png and Figure4_class_enrichment_metrics.csv.

Usage:
    python analysis_scripts/fig4_class_enrichment.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV] [--boot N]
"""
import os
import sys
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from fig_si_extended_classes import boot_stats  # noqa: E402

FONT = 12
GREY = '#666666'
BAND = '#efefef'
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.8,
})

# Colours and markers match Figure 4 v2 and the SI figure.
SERIES = [
    ('pass_R2', 'R2', '#0072B2', 'o'),
    ('pass_R3', 'R3', '#E69F00', 'o'),
    ('onhull', 'on-hull', '#2ECC40', 'o'),
    ('hull_R3', 'on-hull + R3', '#CC79A7', 'D'),
]
MIXED_NO_R2 = 'mixed with P, As, C, Si or H'


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    no_r2_mixed = (df['model'] == 'MXX') & (df['r2_evaluable'] == 0) & \
                  (df['chem_class'] == 'other mixed-anion')
    df['chem_label'] = np.where(no_r2_mixed, MIXED_NO_R2, df['chem_class'])
    df['onhull'] = (df['energy_above_hull'] <= ehull).astype(float)
    df['hull_R3'] = np.where(df['pass_R3'].notna(),
                             ((df['onhull'] == 1) & (df['pass_R3'] == 1)).astype(float), np.nan)
    return df


def create_figure(df, ehull, n_boot):
    rng = np.random.default_rng(0)
    sizes = df.groupby('chem_label').size().sort_values(ascending=False)
    rows = [('All classes', df)] + [(c, df[df['chem_label'] == c]) for c in sizes.index]
    n_r = len(rows)

    fig_h = 28 + 7.2 * n_r
    fig = plt.figure(figsize=(170 / 25.4, fig_h / 25.4))
    bottom, top = 15 / fig_h, 1 - 11 / fig_h
    ax = fig.add_axes([0.445, bottom, 0.53, top - bottom])

    out, labels = [], []
    for i, (label, sub) in enumerate(rows):
        sub = sub.reset_index(drop=True)
        if i % 2 == 1:
            ax.axhspan(i - 0.5, i + 0.5, color=BAND, zorder=0, lw=0)
        npos = int((sub.icsd_positive == 1).sum())
        no_r2 = sub['pass_R2'].isna().all()
        labels.append(f"{label}{' (no R2)' if no_r2 else ''}  [{len(sub):,}; {npos:,} in ICSD]")
        idx = rng.integers(0, len(sub), size=(n_boot, len(sub)))
        for j, (col, name, colour, marker) in enumerate(SERIES):
            st = boot_stats(sub, col, idx) if npos else None
            if st is None or not np.isfinite(st['enr']):
                continue
            out.append({'class': label, 'selection': name, **st})
            yy = i + (j - 1.5) * 0.18
            lo = st['enr'] - st['enr_lo'] if np.isfinite(st['enr_lo']) else 0
            hi = st['enr_hi'] - st['enr'] if np.isfinite(st['enr_hi']) else 0
            ax.errorbar(st['enr'], yy, xerr=[[lo], [hi]], fmt='none', ecolor=colour,
                        elinewidth=1.0, zorder=3)
            ax.scatter(st['enr'], yy, s=30, marker=marker, color=colour, edgecolor='white',
                       lw=0.6, zorder=4)

    ax.axvline(1.0, ls=':', c=GREY, lw=1.0, zorder=1)
    ax.set_yticks(range(n_r))
    ax.set_yticklabels(labels, fontsize=FONT - 4)
    ax.get_yticklabels()[0].set_fontweight('bold')
    ax.set_ylim(n_r - 0.5, -0.5)
    ax.set_xscale('log')
    ax.set_xlim(0.5, 7)
    ax.set_xticks([0.5, 0.75, 1, 1.5, 2, 3, 5])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.tick_params(axis='x', which='both', direction='in', top=True, labelsize=FONT - 3.5)
    ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Enrichment (precision / class base rate)', fontsize=FONT - 2)
    handles = [Line2D([], [], marker=m, ls='', color=c, markersize=6, label=n)
               for _, n, c, m in SERIES]
    ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=4,
              frameon=False, fontsize=FONT - 3.5, handletextpad=0.3, columnspacing=1.3)
    # Definitions and notes live in the figure caption
    # (output_data/mp_scale_extended/figure_captions.txt).
    return fig, pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input_csv', nargs='?', default=str(
        PROJECT_ROOT / 'output_data' / 'mp_scale_extended' / 'mp_eval_per_row.csv'))
    ap.add_argument('output_dir', nargs='?', default=None)
    ap.add_argument('--ehull', type=float, default=0.001)
    ap.add_argument('--boot', type=int, default=1000)
    a = ap.parse_args()
    if not os.path.exists(a.input_csv):
        print(f'Error: not found: {a.input_csv}')
        return 1
    out_dir = a.output_dir or os.path.dirname(os.path.abspath(a.input_csv))
    df = load(a.input_csv, a.ehull)
    fig, table = create_figure(df, a.ehull, a.boot)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, 'Figure4_class_enrichment')
    fig.savefig(stem + '.pdf')
    fig.savefig(stem + '.png', dpi=300)
    table.to_csv(stem + '_metrics.csv', index=False, float_format='%.4f')
    print(f'Saved:\n  {stem}.pdf\n  {stem}.png\n  {stem}_metrics.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
