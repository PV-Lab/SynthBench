"""
Figure 4, version 3: the global picture on every evaluated compound.

Same design as fig4_redraw_v2.py (panels a and b), run on the full extended list
(clean + groups A, B, C; run_mp_scale_extended.py) instead of the clean set.
The class-resolved picture is a separate figure (fig4_class_enrichment.py), so
v2's per-class panel c is dropped here.

R2 cannot be evaluated where an anion has no Shannon radius (pnictides,
carbides, hydrides, silicides and mixed anions containing them). Selections that
need R2 (R2, R2∩R3, on-hull + R2∩R3) are therefore computed on the compounds
where R2 is defined, and panel a shows the rest as a grey "not evaluable"
segment, so every row still accounts for the whole population.

Panel a  Outcome bars for each selection, ICSD-present and ICSD-absent separately.
Panel b  Precision-recall with bootstrap 95% intervals, F1 contours, the base rate,
         a right-hand enrichment axis, and the on-hull -> on-hull + R3 arrow.
         R2-based points use the R2-evaluable subset (hollow markers).

Writes Figure4_v3.pdf/.png and Figure4_v3_metrics.csv.

Usage:
    python analysis_scripts/fig4_redraw_v3.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV] [--boot N]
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

FONT = 12
INK = '#000000'
C_KEPT_P = '#1B7F4B'   # ICSD-present, kept
C_MISS_P = '#C1443C'   # ICSD-present, rejected
C_KEPT_N = '#E8A33D'   # ICSD-absent, kept
C_MISS_N = '#A8D5BA'   # ICSD-absent, rejected
C_NA = '#D9D9D9'       # selection not evaluable (no Shannon radius)
GREY = '#666666'

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.8,
})

CAP = '∩'
R23, R123 = f'R2{CAP}R3', f'R1{CAP}R2{CAP}R3'
COLOURS = {'R1': '#56B4E9', 'R2': '#0072B2', 'R3': '#E69F00', R23: '#009E73', R123: '#009E73',
           'on-hull': '#2ECC40', 'on-hull + R3': '#CC79A7',
           f'on-hull + {R23}': '#332288', f'on-hull + {R123}': '#332288'}


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    df['onhull'] = (df['energy_above_hull'] <= ehull).astype(float)
    r2 = df['pass_R2'].notna()
    r3 = df['pass_R3'].notna()
    both = lambda a, b, ok: np.where(ok, ((a == 1) & (b == 1)).astype(float), np.nan)
    df['pass_R23'] = both(df['pass_R2'], df['pass_R3'], r2 & r3)
    df['hull_R3'] = both(df['onhull'], df['pass_R3'], r3)
    df['hull_R23'] = both(df['onhull'], df['pass_R23'], r2 & r3)
    df['hull_R123'] = np.where(df['pass_R1R2R3'].notna(),
                               ((df['onhull'] == 1) & (df['pass_R1R2R3'] == 1)).astype(float), np.nan)
    return df


def selections(df):
    m = df['pass_R1R2R3'].notna() & df['pass_R23'].notna()
    redundant = bool((df.loc[m, 'pass_R1R2R3'] == df.loc[m, 'pass_R23']).all())
    combo = R23 if redundant else R123
    return [('pass_R1', 'R1'), ('pass_R2', 'R2'), ('pass_R3', 'R3'),
            ('pass_R23' if redundant else 'pass_R1R2R3', combo),
            ('onhull', 'on-hull'), ('hull_R3', 'on-hull + R3'),
            ('hull_R23' if redundant else 'hull_R123', f'on-hull + {combo}')], combo


def split_counts(df, col):
    pos = df['icsd_positive'] == 1
    c = df[col]
    return dict(pos_kept=int(((c == 1) & pos).sum()), pos_rej=int(((c == 0) & pos).sum()),
                pos_na=int((c.isna() & pos).sum()),
                neg_kept=int(((c == 1) & ~pos).sum()), neg_rej=int(((c == 0) & ~pos).sum()),
                neg_na=int((c.isna() & ~pos).sum()))


def bootstrap(df, cols, n_boot, seed=0):
    """Precision, recall, enrichment and 95% intervals, each on the rows where it is defined."""
    rng = np.random.default_rng(seed)
    y = (df['icsd_positive'] == 1).to_numpy()
    idx = rng.integers(0, len(df), size=(n_boot, len(df)))
    yb = y[idx]
    base = y.mean()
    out = {}
    for col in cols:
        v = df[col].to_numpy()
        d = ~np.isnan(v)
        s = v == 1
        def prf(ss, yy, dd):
            tp = (ss & yy & dd).sum(axis=-1)
            with np.errstate(divide='ignore', invalid='ignore'):
                p = tp / (ss & dd).sum(axis=-1)
                return p, tp / (yy & dd).sum(axis=-1), p / (yy & dd).sum(axis=-1) * dd.sum(axis=-1)
        p, r, e = prf(s, y, d)
        pb, rb, eb = prf(s[idx], yb, d[idx])
        out[col] = dict(n_defined=int(d.sum()), prec=p, rec=r, f1=2 * p * r / (p + r), enr=e,
                        prec_lo=np.nanpercentile(pb, 2.5), prec_hi=np.nanpercentile(pb, 97.5),
                        rec_lo=np.nanpercentile(rb, 2.5), rec_hi=np.nanpercentile(rb, 97.5),
                        enr_lo=np.nanpercentile(eb, 2.5), enr_hi=np.nanpercentile(eb, 97.5),
                        partial=bool(d.sum() < len(df)), _pb=pb)
    return out, base


def create_figure(df, ehull, n_boot):
    sels, combo = selections(df)
    stats, base = bootstrap(df, [c for c, _ in sels], n_boot)
    pos = df['icsd_positive'] == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    n_r2 = int(df['pass_R2'].notna().sum())

    fig = plt.figure(figsize=(180 / 25.4, 190 / 25.4))
    A_TOP, A_BOTTOM, A_LEFT, A_RIGHT = 0.875, 0.535, 0.17, 0.99

    # ------------------------------------------------------------ panel a ---
    ga = gs.GridSpec(1, 2, figure=fig, wspace=0.09, top=A_TOP, bottom=A_BOTTOM,
                     left=A_LEFT, right=A_RIGHT, width_ratios=[n_pos, n_neg])
    ax0, ax1 = fig.add_subplot(ga[0]), fig.add_subplot(ga[1])
    rows = [(lab, split_counts(df, col)) for col, lab in sels]
    y = np.arange(len(rows))[::-1]
    h = 0.68
    for ax, keys, colours, total, title in [
            (ax0, ('pos_kept', 'pos_rej', 'pos_na'), (C_KEPT_P, C_MISS_P, C_NA), n_pos,
             f'{n_pos:,} present in ICSD'),
            (ax1, ('neg_rej', 'neg_kept', 'neg_na'), (C_MISS_N, C_KEPT_N, C_NA), n_neg,
             f'{n_neg:,} absent from ICSD')]:
        left = np.zeros(len(rows))
        for k, colour in zip(keys, colours):
            vals = np.array([r[1][k] for r in rows], float)
            ax.barh(y, vals, height=h, left=left, color=colour, edgecolor='white',
                    linewidth=0.9, zorder=3)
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
    handles = [Patch(facecolor=c) for c in (C_KEPT_P, C_MISS_P, C_KEPT_N, C_MISS_N, C_NA)]
    fig.legend(handles, ['True positive', 'False negative', 'False positive', 'True negative',
                         'Not evaluable'],
               frameon=False, fontsize=FONT - 3.5, loc='upper center',
               bbox_to_anchor=(0.57, A_TOP + 0.075), ncol=5, handlelength=1.1,
               handletextpad=0.45, columnspacing=1.1)
    # Panel letters only; titles, notes and definitions live in the figure caption
    # (output_data/mp_scale_extended/figure_captions.txt).
    fig.text(0.012, 0.985, 'a', fontsize=FONT + 2, fontweight='bold', va='top')

    # ------------------------------------------------------------ panel b ---
    B_TOP, B_BOTTOM, B_LEFT, B_RIGHT = 0.445, 0.065, 0.17, 0.86
    axb = fig.add_axes([B_LEFT, B_BOTTOM, B_RIGHT - B_LEFT, B_TOP - B_BOTTOM])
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
        i = np.where(m)[0][-1]
        if rr[i] > 0.99 and pp[i] > y_lo + 0.25 * (y_hi - y_lo):
            axb.text(0.995, pp[i], f'F1={f1:.2f}', fontsize=FONT - 6, color='#9a9a9a',
                     ha='right', va='bottom', zorder=1)
    axb.axhline(base, ls=':', c=GREY, lw=1.1, zorder=2)
    axb.text(0.93, base + 0.004, f'base rate {base:.2f}', ha='right', va='bottom',
             fontsize=FONT - 4, color=GREY)

    # Direct labels, offset in points from each marker (tuned for this layout);
    # every label keeps a short leader line back to its marker.
    OFFSET = {'R1': (-16, 16), 'R2': (0, -20), 'R3': (14, -18), R23: (-44, -6), R123: (-52, -6),
              'on-hull': (30, 4), 'on-hull + R3': (0, 18),
              f'on-hull + {R23}': (0, 18), f'on-hull + {R123}': (0, 18)}
    for lab, s in pts.items():
        c = COLOURS[lab]
        hollow = s['partial']
        axb.errorbar(s['rec'], s['prec'],
                     xerr=[[s['rec'] - s['rec_lo']], [s['rec_hi'] - s['rec']]],
                     yerr=[[s['prec'] - s['prec_lo']], [s['prec_hi'] - s['prec']]],
                     fmt='none', ecolor=c, elinewidth=1.0, capsize=0, zorder=5)
        axb.scatter(s['rec'], s['prec'], s=70, zorder=6, lw=1.5,
                    facecolor='white' if hollow else c, edgecolor=c)
        axb.annotate(lab + (' *' if hollow else ''), xy=(s['rec'], s['prec']),
                     xytext=OFFSET.get(lab, (10, 10)), textcoords='offset points',
                     fontsize=FONT - 4, color=c, ha='center', va='center', zorder=7,
                     arrowprops=dict(arrowstyle='-', color=c, lw=0.6, shrinkA=1, shrinkB=5))

    h0, h1 = pts['on-hull'], pts['on-hull + R3']
    gain = h1['_pb'] - h0['_pb']
    g_lo, g_hi = np.nanpercentile(gain, [2.5, 97.5])
    axb.annotate('', xy=(h1['rec'], h1['prec']), xytext=(h0['rec'], h0['prec']),
                 arrowprops=dict(arrowstyle='-|>', color='#555555', lw=1.1, shrinkA=6, shrinkB=6,
                                 mutation_scale=10), zorder=4)
    axb.set_xlim(x_lo, 1.0)
    axb.set_ylim(y_lo, y_hi)
    axb.set_xlabel('Recall (ICSD-present retained)', fontsize=FONT - 2)
    axb.set_ylabel('Precision', fontsize=FONT - 1)
    axb.tick_params(which='both', direction='in', top=True, labelsize=FONT - 2.5)
    axb.tick_params(which='minor', length=2.5)
    axb.tick_params(which='major', length=4.5)
    axb.minorticks_on()
    axe = axb.secondary_yaxis('right', functions=(lambda p: p / base, lambda e: e * base))
    axe.set_ylabel('Enrichment (precision / base rate)', fontsize=FONT - 2, labelpad=4)
    axe.tick_params(which='both', direction='in', labelsize=FONT - 2.5)
    fig.text(0.012, B_TOP + 0.035, 'b', fontsize=FONT + 2, fontweight='bold', va='bottom')

    table = [{'selection': lab, **{k: v for k, v in stats[col].items() if not k.startswith('_')}}
             for col, lab in sels]
    table.append({'selection': 'on-hull + R3 minus on-hull (precision)',
                  'prec': h1['prec'] - h0['prec'], 'prec_lo': g_lo, 'prec_hi': g_hi})
    return fig, pd.DataFrame(table)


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
    stem = os.path.join(out_dir, 'Figure4_v3')
    fig.savefig(stem + '.pdf')
    fig.savefig(stem + '.png', dpi=300)
    table.to_csv(stem + '_metrics.csv', index=False, float_format='%.4f')
    print(table[['selection', 'n_defined', 'prec', 'prec_lo', 'prec_hi', 'rec', 'f1', 'enr']]
          .to_string(index=False, float_format=lambda v: f'{v:.3f}'))
    print(f'\nSaved:\n  {stem}.pdf\n  {stem}.png\n  {stem}_metrics.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
