"""
Figure 4 at chemistry-class resolution: enrichment of every selection in every class.

One heat map, no gaps. Rows are chemistry classes (clean and extended compounds
merged, single-anion classes first, then two-anion classes, largest first),
with an "All classes" row on top. Columns are the selections. Colour is
enrichment, precision divided by the class's own base rate, on a log scale
centred on 1: grey = no better than chance, blue = kept compounds are more often
in ICSD, orange = worse than chance. Hatched cells: R2 cannot be evaluated
(the anion has no Shannon radius).

Input is the per-row CSV of run_mp_scale_extended.py (all groups). Writes
Figure4_class_heatmap.pdf/.png and Figure4_class_heatmap_values.csv.

Usage:
    python analysis_scripts/fig4_class_heatmap.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV]
"""
import os
import sys
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]

FONT = 12
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.8,
    'hatch.color': '#9a9a9a', 'hatch.linewidth': 0.6,
})

CAP = '∩'
COLUMNS = [
    ('pass_R1', 'R1'),
    ('pass_R2', 'R2'),
    ('pass_R3', 'R3'),
    ('pass_R23', f'R2{CAP}R3'),
    ('onhull', 'on-hull'),
    ('hull_R3', 'on-hull\n+ R3'),
    ('hull_R23', f'on-hull\n+ R2{CAP}R3'),
]
SINGLE = ['oxide', 'halide', 'chalcogenide', 'nitride', 'pnictide', 'silicide', 'carbide', 'hydride']
MIXED_NO_R2 = 'mixed with P, As, C, Si or H'

# Diverging: orange (below chance) -> neutral grey (chance) -> blue (enriched).
# Grey sits exactly at the midpoint, which TwoSlopeNorm maps to enrichment 1.
CMAP = LinearSegmentedColormap.from_list(
    'enrichment', [(0.0, '#B35806'), (0.25, '#F1A340'), (0.5, '#EDEDED'),
                   (0.68, '#92C5DE'), (0.84, '#2166AC'), (1.0, '#0B3C6E')], N=256)
E_MIN, E_MAX = 0.5, 4.0


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    df['family'] = np.where(df['model'] == 'ABX', 'Single anion', 'Two anions')
    no_r2_mixed = (df['model'] == 'MXX') & (df['r2_evaluable'] == 0) & \
                  (df['chem_class'] == 'other mixed-anion')
    df['chem_label'] = np.where(no_r2_mixed, MIXED_NO_R2, df['chem_class'])
    df['onhull'] = (df['energy_above_hull'] <= ehull).astype(float)
    r2 = df['pass_R2'].notna()
    both = lambda a, b, ok: np.where(ok, ((a == 1) & (b == 1)).astype(float), np.nan)
    df['pass_R23'] = both(df['pass_R2'], df['pass_R3'], r2)
    df['hull_R3'] = both(df['onhull'], df['pass_R3'], df['pass_R3'].notna())
    df['hull_R23'] = both(df['onhull'], df['pass_R23'], r2)
    return df


def enrichment(sub, col):
    """Precision / base rate on rows where col is defined; NaN if undefined."""
    d = sub[sub[col].notna()]
    if d.empty:
        return np.nan, 0
    y = d['icsd_positive'] == 1
    kept = d[col] == 1
    if kept.sum() == 0 or y.mean() == 0:
        return np.nan, int(len(d))
    return (y & kept).sum() / kept.sum() / y.mean(), int(len(d))


def row_order(df):
    rows = [('All classes', df)]
    for family, names in (('Single anion', SINGLE), ('Two anions', None)):
        fam = df[df['family'] == family]
        sizes = fam.groupby('chem_label').size()
        if names:
            labels = [c for c in names if c in sizes.index]
            labels += [c for c in sizes.sort_values(ascending=False).index if c not in labels]
        else:
            labels = [c for c in sizes.sort_values(ascending=False).index if c != MIXED_NO_R2]
            labels += [MIXED_NO_R2] if MIXED_NO_R2 in sizes.index else []
        rows += [(c, fam[fam['chem_label'] == c]) for c in labels]
    return rows


def create_figure(df, ehull):
    rows = row_order(df)
    n_r, n_c = len(rows), len(COLUMNS)
    values = np.full((n_r, n_c), np.nan)
    na = np.zeros((n_r, n_c), bool)
    out = []
    for i, (label, sub) in enumerate(rows):
        for j, (col, name) in enumerate(COLUMNS):
            e, n_def = enrichment(sub, col)
            values[i, j] = e
            na[i, j] = n_def == 0
            out.append({'class': label, 'selection': name.replace('\n', ' '),
                        'n': len(sub), 'n_icsd': int((sub.icsd_positive == 1).sum()),
                        'enrichment': e})

    fig_w, fig_h = 150 / 25.4, (42 + 6.0 * n_r) / 25.4
    fig = plt.figure(figsize=(fig_w, fig_h))
    left, right = 0.40, 0.84
    top, bottom = 1 - 27 / (fig_h * 25.4), 12 / (fig_h * 25.4)
    ax = fig.add_axes([left, bottom, right - left, top - bottom])

    norm = TwoSlopeNorm(vmin=np.log(E_MIN), vcenter=0.0, vmax=np.log(E_MAX))
    with np.errstate(divide='ignore'):
        logv = np.log(np.clip(values, E_MIN, E_MAX))
    shown = np.ma.masked_invalid(logv)
    cmap = CMAP.copy()
    cmap.set_bad('white')
    mesh = ax.pcolormesh(np.arange(n_c + 1), np.arange(n_r + 1), shown, cmap=cmap, norm=norm,
                         edgecolors='none', antialiased=False)
    for i in range(n_r):
        for j in range(n_c):
            if na[i, j]:
                ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=False, hatch='////',
                                           lw=0, zorder=3))
    ax.set_xlim(0, n_c)
    ax.set_ylim(n_r, 0)

    fam_of = ['All classes'] + [df.loc[sub.index[0], 'family'] for _, sub in rows[1:]]
    ax.set_xticks(np.arange(n_c) + 0.5)
    ax.set_xticklabels([n.replace('\n', ' ') for _, n in COLUMNS], fontsize=FONT - 3.5,
                       rotation=40, ha='left', rotation_mode='anchor')
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(n_r) + 0.5)
    ax.set_yticklabels([f'{label}  ({len(sub):,})' for label, sub in rows], fontsize=FONT - 3.5)
    ax.get_yticklabels()[0].set_fontweight('bold')
    ax.tick_params(length=0, pad=3)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # Family labels to the left of the class names.
    for family in ('Single anion', 'Two anions'):
        idx = [i for i, f in enumerate(fam_of) if f == family]
        if idx:
            ax.text(-0.69, (idx[0] + idx[-1] + 1) / 2, family, transform=ax.get_yaxis_transform(),
                    rotation=90, ha='center', va='center', fontsize=FONT - 2.5, fontweight='bold')

    cax = fig.add_axes([0.875, bottom + 0.12 * (top - bottom), 0.025, 0.76 * (top - bottom)])
    ticks = [0.5, 0.75, 1, 1.5, 2, 3, 4]
    cb = fig.colorbar(mesh, cax=cax, ticks=np.log(ticks))
    cb.ax.set_yticklabels([f'{t:g}' for t in ticks], fontsize=FONT - 4)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2)
    cb.set_label('Enrichment (precision / class base rate)', fontsize=FONT - 3.5)

    fig.text(0.5, 3 / (fig_h * 25.4),
             f'Class sizes in brackets. on-hull: E_hull ≤ {ehull * 1000:g} meV/atom. '
             'Grey = chance; hatched = R2 not available (no Shannon radius for the anion).\n'
             'Values below 0.5 are shown at 0.5 (mixed chalcogenide: R2 keeps no ICSD compound).',
             fontsize=FONT - 5.5, color='#666666', ha='center', va='bottom')
    return fig, pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input_csv', nargs='?', default=str(
        PROJECT_ROOT / 'output_data' / 'mp_scale_extended' / 'mp_eval_per_row.csv'))
    ap.add_argument('output_dir', nargs='?', default=None)
    ap.add_argument('--ehull', type=float, default=0.001)
    a = ap.parse_args()
    if not os.path.exists(a.input_csv):
        print(f'Error: not found: {a.input_csv}')
        return 1
    out_dir = a.output_dir or os.path.dirname(os.path.abspath(a.input_csv))
    df = load(a.input_csv, a.ehull)
    fig, table = create_figure(df, a.ehull)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, 'Figure4_class_heatmap')
    fig.savefig(stem + '.pdf')
    fig.savefig(stem + '.png', dpi=300)
    table.to_csv(stem + '_values.csv', index=False, float_format='%.4f')
    print(f'Saved:\n  {stem}.pdf\n  {stem}.png\n  {stem}_values.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
