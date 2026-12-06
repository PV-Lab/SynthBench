"""
Figure 4, version 2: Materials-Project-scale application of the composition filters.

A separate copy of fig4_redraw.py so the two layouts can be compared and merged
later. Same styling and page layout; the changes answer one question the
original could not show: do the composition filters add anything on top of
thermodynamic stability?

Panel a  Outcome bars for each selection, ICSD-present and ICSD-absent shown
         separately. Adds on-hull + R3 and on-hull + R2∩R3. When R1∩R2∩R3
         equals R2∩R3 row for row (R1 rejects nothing that R2/R3 keep under
         leave-one-out), the row is labelled R2∩R3 and a note says so.
Panel b  Precision-recall, zoomed to where the selections sit, with bootstrap
         95% intervals, F1 contours, the base rate, a right-hand enrichment
         axis, and an arrow for the precision gained by adding R3 to on-hull.
Panel c  Enrichment by chemistry (each class against its own base rate) for
         R2, R3, on-hull and on-hull + R3, with bootstrap 95% intervals. Only
         classes present in the input are drawn.

Also writes Figure4_v2_metrics.csv with every number plotted.

Usage:
    python analysis_scripts/fig4_redraw_v2.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV] [--boot N]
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
A_TOP, A_BOTTOM, A_LEFT, A_RIGHT = 0.845, 0.462, 0.170, 0.990
B_TOP, B_BOTTOM, B_LEFT, B_RIGHT = 0.372, 0.070, 0.088, 0.445
C_TOP, C_BOTTOM, C_LEFT, C_RIGHT = 0.372, 0.070, 0.625, 0.990

CAP = '∩'
R23 = f'R2{CAP}R3'
R123 = f'R1{CAP}R2{CAP}R3'

COLOURS = {
    'R1': '#56B4E9', 'R2': '#0072B2', 'R3': '#E69F00',
    R23: '#009E73', R123: '#009E73',
    'on-hull': '#2ECC40',
    'on-hull + R3': '#CC79A7',
    f'on-hull + {R23}': '#332288', f'on-hull + {R123}': '#332288',
}

CHEM = ['oxide', 'halide', 'chalcogenide', 'nitride', 'hydride', 'carbide']


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    df['onhull'] = (df['energy_above_hull'] <= ehull).astype(float)
    # Every derived selection is undefined where R2 or R3 is undefined, so an
    # unevaluable composition is never silently counted as rejected.
    defined = df['pass_R2'].notna() & df['pass_R3'].notna()
    def both(a, b):
        return np.where(defined, ((a == 1) & (b == 1)).astype(float), np.nan)
    df['pass_R23'] = both(df['pass_R2'], df['pass_R3'])
    df['hull_R3'] = both(df['onhull'], df['pass_R3'])
    df['hull_R23'] = both(df['onhull'], df['pass_R23'])
    return df


def r1_redundant(df):
    """True when R1∩R2∩R3 and R2∩R3 agree on every evaluable row."""
    m = df['pass_R1R2R3'].notna() & df['pass_R23'].notna()
    return bool((df.loc[m, 'pass_R1R2R3'] == df.loc[m, 'pass_R23']).all())


def selections(df):
    combo = R23 if r1_redundant(df) else R123
    combo_col = 'pass_R23' if combo == R23 else 'pass_R1R2R3'
    return [
        ('pass_R1', 'R1'),
        ('pass_R2', 'R2'),
        ('pass_R3', 'R3'),
        (combo_col, combo),
        ('onhull', 'on-hull'),
        ('hull_R3', 'on-hull + R3'),
        ('hull_R23' if combo == R23 else 'composite_R123', f'on-hull + {combo}'),
    ], combo


def split_counts(df, col):
    pos = df['icsd_positive'] == 1
    c = df[col]
    return dict(pos_kept=int(((c == 1) & pos).sum()), pos_rej=int(((c == 0) & pos).sum()),
                neg_kept=int(((c == 1) & ~pos).sum()), neg_rej=int(((c == 0) & ~pos).sum()))


def prf(sel, y):
    """Precision, recall for boolean arrays; works row-wise on 2-D bootstrap stacks."""
    tp = (sel & y).sum(axis=-1)
    kept = sel.sum(axis=-1)
    npos = y.sum(axis=-1)
    with np.errstate(divide='ignore', invalid='ignore'):
        return tp / kept, tp / npos


def bootstrap(df, cols, n_boot, seed=0):
    """Point estimates and 95% intervals for precision, recall and enrichment."""
    rng = np.random.default_rng(seed)
    y = (df['icsd_positive'] == 1).to_numpy()
    idx = rng.integers(0, len(df), size=(n_boot, len(df)))
    yb = y[idx]
    base = y.mean()
    base_b = yb.mean(axis=1)
    out = {}
    for col in cols:
        s = (df[col] == 1).to_numpy()
        p, r = prf(s, y)
        pb, rb = prf(s[idx], yb)
        out[col] = dict(prec=p, rec=r, f1=2 * p * r / (p + r), enr=p / base,
                        prec_lo=np.nanpercentile(pb, 2.5), prec_hi=np.nanpercentile(pb, 97.5),
                        rec_lo=np.nanpercentile(rb, 2.5), rec_hi=np.nanpercentile(rb, 97.5),
                        enr_lo=np.nanpercentile(pb / base_b, 2.5),
                        enr_hi=np.nanpercentile(pb / base_b, 97.5),
                        _pb=pb)
    return out, base


def create_figure(df, ehull, n_boot):
    sels, combo = selections(df)
    if combo == R123:
        df['composite_R123'] = np.where(df['pass_R1R2R3'].isna(), np.nan,
                                        ((df['pass_R1R2R3'] == 1) & (df['onhull'] == 1)).astype(float))
    ev = df[df['pass_R2'].notna() & df['pass_R3'].notna()].reset_index(drop=True)
    stats, base = bootstrap(ev, [c for c, _ in sels], n_boot)
    ev_pos = ev['icsd_positive'] == 1
    n_pos, n_neg = int(ev_pos.sum()), int((~ev_pos).sum())

    fig = plt.figure(figsize=(180 / 25.4, 235 / 25.4))

    # ------------------------------------------------------------ panel a ---
    ga = gs.GridSpec(1, 2, figure=fig, wspace=0.09,
                     top=A_TOP, bottom=A_BOTTOM, left=A_LEFT, right=A_RIGHT,
                     width_ratios=[n_pos, n_neg])
    ax0, ax1 = fig.add_subplot(ga[0]), fig.add_subplot(ga[1])
    rows = [(lab, split_counts(ev, col)) for col, lab in sels]
    y = np.arange(len(rows))[::-1]
    h = 0.68
    for ax, keys, colours, total, title in [
            (ax0, ('pos_kept', 'pos_rej'), (C_KEPT_P, C_MISS_P), n_pos,
             f'{n_pos:,} present in ICSD'),
            (ax1, ('neg_rej', 'neg_kept'), (C_MISS_N, C_KEPT_N), n_neg,
             f'{n_neg:,} absent from ICSD')]:
        left = np.zeros(len(rows))
        for k, colour in zip(keys, colours):
            vals = np.array([r[1][k] for r in rows], float)
            ax.barh(y, vals, height=h, left=left, color=colour,
                    edgecolor='white', linewidth=0.9, zorder=3)
            for yi, v, l in zip(y, vals, left):
                if v / total > 0.105:
                    txt = 'white' if colour in (C_KEPT_P, C_MISS_P, C_KEPT_N) else INK
                    ax.text(l + v / 2, yi + 0.14, f'{int(v):,}', ha='center', va='center',
                            fontsize=FONT - 4, fontweight='bold', color=txt, zorder=4)
                    ax.text(l + v / 2, yi - 0.17, f'{100 * v / total:.1f}%', ha='center',
                            va='center', fontsize=FONT - 5.5, color=txt, zorder=4)
            left = left + vals
        ax.set_xlim(0, total)
        ax.set_title(title, fontsize=FONT - 1, pad=6)
        ax.set_xticks([])
        for s in ['top', 'right', 'left', 'bottom']:
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)
    ax0.set_yticks(y)
    ax0.set_yticklabels([r[0] for r in rows], fontsize=FONT - 2.5)
    ax1.set_yticks(y)
    plt.setp(ax1.get_yticklabels(), visible=False)

    handles = [Patch(facecolor=c) for c in (C_KEPT_P, C_MISS_P, C_KEPT_N, C_MISS_N)]
    fig.legend(handles, ['True positive', 'False negative', 'False positive', 'True negative'],
               frameon=False, fontsize=FONT - 3, loc='upper center',
               bbox_to_anchor=(0.57, A_TOP + 0.072), ncol=4, handlelength=1.1,
               handletextpad=0.5, columnspacing=1.4)
    fig.text(0.012, A_TOP + 0.100, 'a  Outcome of individual and combined selections',
             fontsize=FONT, va='bottom')
    if combo == R23:
        fig.text(A_LEFT, A_BOTTOM - 0.022,
                 f'{R123} is identical to {R23}: under leave-one-out, R1 removes no '
                 'composition that R2 and R3 both keep.',
                 fontsize=FONT - 4.5, color=GREY, va='top')

    # ------------------------------------------------------------ panel b ---
    gb = gs.GridSpec(1, 1, figure=fig, top=B_TOP, bottom=B_BOTTOM, left=B_LEFT, right=B_RIGHT)
    axb = fig.add_subplot(gb[0])
    pts = {lab: stats[col] for col, lab in sels}
    recs = [s['rec'] for s in pts.values()]
    precs = [s['prec'] for s in pts.values()]
    x_lo = max(0.0, np.floor((min(recs) - 0.06) * 20) / 20)
    y_lo = np.floor((min(min(precs), base) - 0.04) * 20) / 20
    y_hi = np.ceil((max(precs) + 0.05) * 20) / 20

    rr = np.linspace(0.01, 1.0, 600)
    for f1 in np.arange(0.40, 0.95, 0.05):
        with np.errstate(divide='ignore', invalid='ignore'):
            pp = f1 * rr / (2 * rr - f1)
        m = (pp > y_lo) & (pp < y_hi) & (rr > x_lo)
        if m.sum() < 2:
            continue
        axb.plot(rr[m], pp[m], c='#d4d4d4', lw=0.8, zorder=1)
        # Label only contours that leave through the right edge, clear of the
        # bottom axis and the annotation box.
        i = np.where(m)[0][-1]
        if rr[i] > 0.99 and pp[i] > y_lo + 0.25 * (y_hi - y_lo):
            axb.text(0.995, pp[i], f'F1={f1:.2f}', fontsize=FONT - 6,
                     color='#9a9a9a', ha='right', va='bottom', zorder=1)

    axb.axhline(base, ls=':', c=GREY, lw=1.1, zorder=2)
    axb.text(0.93, base + 0.004, f'base rate {base:.2f}', ha='right', va='bottom',
             fontsize=FONT - 4, color=GREY)

    # Offsets in points from each marker; chosen for this data's layout, and
    # every label keeps a leader line so a shifted label still points home.
    OFFSET = {'R1': (-22, 18), 'R2': (-24, -26), 'R3': (6, -26), R23: (-58, -10),
              R123: (-70, -10), 'on-hull': (24, -4), 'on-hull + R3': (44, 4),
              f'on-hull + {R23}': (24, 24), f'on-hull + {R123}': (30, 24)}
    for lab, s in pts.items():
        c = COLOURS[lab]
        axb.errorbar(s['rec'], s['prec'],
                     xerr=[[s['rec'] - s['rec_lo']], [s['rec_hi'] - s['rec']]],
                     yerr=[[s['prec'] - s['prec_lo']], [s['prec_hi'] - s['prec']]],
                     fmt='none', ecolor=c, elinewidth=1.0, capsize=0, zorder=5)
        axb.scatter(s['rec'], s['prec'], s=70, zorder=6, edgecolor='white', lw=1.2, color=c)
        axb.annotate(lab, xy=(s['rec'], s['prec']), xytext=OFFSET.get(lab, (8, 8)),
                     textcoords='offset points', fontsize=FONT - 4.5, color=c,
                     ha='center', va='center', zorder=7,
                     arrowprops=dict(arrowstyle='-', color=c, lw=0.6, shrinkA=1, shrinkB=5))

    # The finding: what R3 adds on top of stability, with a paired bootstrap CI.
    h0, h1 = pts['on-hull'], pts['on-hull + R3']
    gain = h1['_pb'] - h0['_pb']
    g_lo, g_hi = np.nanpercentile(gain, [2.5, 97.5])
    axb.annotate('', xy=(h1['rec'], h1['prec']), xytext=(h0['rec'], h0['prec']),
                 arrowprops=dict(arrowstyle='-|>', color='#555555', lw=1.1,
                                 shrinkA=6, shrinkB=6, mutation_scale=10), zorder=4)
    axb.text(0.03, 0.035,
             f'Adding R3 to on-hull: precision {h1["prec"] - h0["prec"]:+.3f}\n'
             f'(95% CI {g_lo:+.3f} to {g_hi:+.3f}), recall {h1["rec"] - h0["rec"]:+.3f}',
             transform=axb.transAxes, ha='left', va='bottom', fontsize=FONT - 5,
             color='#333333', zorder=8,
             bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#cccccc', lw=0.6))

    axb.set_xlim(x_lo, 1.0)
    axb.set_ylim(y_lo, y_hi)
    axb.set_xlabel('Recall (ICSD-present retained)', fontsize=FONT - 2)
    axb.set_ylabel('Precision', fontsize=FONT - 1)
    for sp in axb.spines.values():
        sp.set_visible(True)
    axb.tick_params(which='both', direction='in', top=True, labelsize=FONT - 2.5)
    axb.tick_params(which='minor', length=2.5)
    axb.tick_params(which='major', length=4.5)
    axb.minorticks_on()
    # Right-hand axis restates precision as enrichment over the base rate.
    axe = axb.secondary_yaxis('right', functions=(lambda p: p / base, lambda e: e * base))
    axe.set_ylabel('Enrichment (precision / base rate)', fontsize=FONT - 3.5)
    axe.tick_params(which='both', direction='in', labelsize=FONT - 3)
    fig.text(0.012, B_TOP + 0.022, 'b  Precision and recall', fontsize=FONT, va='bottom')

    # ------------------------------------------------------------ panel c ---
    gc = gs.GridSpec(1, 1, figure=fig, top=C_TOP, bottom=C_BOTTOM, left=C_LEFT, right=C_RIGHT)
    axc = fig.add_subplot(gc[0])
    SERIES = [('pass_R2', 'R2'), ('pass_R3', 'R3'), ('onhull', 'on-hull'),
              ('hull_R3', 'on-hull + R3')]
    chems = [c for c in CHEM if (ev['chem_class'] == c).any()]
    chems += sorted(set(ev['chem_class']) - set(chems))
    per_class = {}
    for chem in chems:
        sub = ev[ev['chem_class'] == chem].reset_index(drop=True)
        per_class[chem], _ = bootstrap(sub, [c for c, _ in SERIES], n_boot, seed=1)
    xc = np.arange(len(chems))
    w = 0.8 / len(SERIES)
    top = 0
    for k, (col, lab) in enumerate(SERIES):
        v = np.array([per_class[c][col]['enr'] for c in chems])
        lo = np.array([per_class[c][col]['enr_lo'] for c in chems])
        hi = np.array([per_class[c][col]['enr_hi'] for c in chems])
        xs = xc + (k - (len(SERIES) - 1) / 2) * w
        axc.bar(xs, v, w, color=COLOURS[lab], label=lab, zorder=3)
        axc.errorbar(xs, v, yerr=[v - lo, hi - v], fmt='none', ecolor='#333333',
                     elinewidth=0.8, capsize=1.5, zorder=4)
        top = max(top, np.nanmax(hi))
    axc.axhline(1.0, ls=':', c=GREY, lw=1.1, zorder=4)
    axc.set_xticks(xc)
    short = {'chalcogenide': 'chalco-\ngenide'}
    axc.set_xticklabels([f'{short.get(c, c)}\nn={int((ev.chem_class == c).sum()):,}'
                         for c in chems], fontsize=FONT - 4.5)
    axc.set_ylabel('Enrichment (precision / class base rate)', fontsize=FONT - 2.5)
    axc.set_ylim(0, top * 1.18)
    for sp in axc.spines.values():
        sp.set_visible(True)
    axc.tick_params(which='both', direction='in', top=True, right=True, labelsize=FONT - 2.5)
    axc.tick_params(axis='x', which='both', length=0)
    axc.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator())
    axc.legend(frameon=False, fontsize=FONT - 4.5, loc='upper left', ncol=2,
               handlelength=1.0, columnspacing=0.9, handletextpad=0.4)
    fig.text(C_LEFT - 0.105, C_TOP + 0.022, 'c  Performance across chemistries',
             fontsize=FONT, va='bottom')

    fig.text(0.5, 0.992,
             f'Database-scale analysis of {len(ev):,} evaluable Materials Project candidates',
             fontsize=FONT + 1, ha='center', va='top')
    fig.text(0.5, 0.010,
             f'on-hull: E_hull ≤ {ehull * 1000:g} meV/atom. Error bars: bootstrap 95% '
             f'intervals ({n_boot:,} resamples).', fontsize=FONT - 5, color=GREY, ha='center')

    rows_out = []
    for col, lab in sels:
        s = stats[col]
        rows_out.append({'selection': lab, 'class': 'all', 'n': len(ev),
                         **{k: v for k, v in s.items() if not k.startswith('_')}})
    for chem in chems:
        for col, lab in SERIES:
            s = per_class[chem][col]
            rows_out.append({'selection': lab, 'class': chem,
                             'n': int((ev.chem_class == chem).sum()),
                             **{k: v for k, v in s.items() if not k.startswith('_')}})
    rows_out.append({'selection': 'on-hull + R3 minus on-hull (precision)', 'class': 'all',
                     'n': len(ev), 'prec': h1['prec'] - h0['prec'],
                     'prec_lo': g_lo, 'prec_hi': g_hi})
    return fig, pd.DataFrame(rows_out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input_csv', nargs='?', default=str(
        PROJECT_ROOT / 'output_data' / 'mp_scale_clean_single_anion_loo' / 'mp_eval_per_row.csv'))
    ap.add_argument('output_dir', nargs='?', default=None,
                    help='defaults to the folder holding INPUT_CSV')
    ap.add_argument('--ehull', type=float, default=0.001,
                    help='energy above hull threshold, eV/atom (default 0.001)')
    ap.add_argument('--boot', type=int, default=1000, help='bootstrap resamples (default 1000)')
    a = ap.parse_args()

    if not os.path.exists(a.input_csv):
        print(f'Error: not found: {a.input_csv}')
        return 1
    out_dir = a.output_dir or os.path.dirname(os.path.abspath(a.input_csv))

    df = load(a.input_csv, a.ehull)
    fig, table = create_figure(df, a.ehull, a.boot)
    os.makedirs(out_dir, exist_ok=True)
    pdf = os.path.join(out_dir, 'Figure4_v2.pdf')
    png = os.path.join(out_dir, 'Figure4_v2.png')
    csv_path = os.path.join(out_dir, 'Figure4_v2_metrics.csv')
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    table.to_csv(csv_path, index=False, float_format='%.4f')

    overall = table[table['class'] == 'all']
    print(overall[['selection', 'prec', 'prec_lo', 'prec_hi', 'rec', 'f1', 'enr']]
          .to_string(index=False, float_format=lambda v: f'{v:.3f}'))
    print(f'\nSaved:\n  {pdf}\n  {png}\n  {csv_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
