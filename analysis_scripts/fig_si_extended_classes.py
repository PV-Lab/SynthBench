"""
Supplementary figure: composition filters on the chemistries outside the clean
single-anion set, grouped by chemistry.

Panel a  Precision-recall for the two chemical families, single anion and two
         anions, with bootstrap 95% intervals. Only selections defined for every
         compound are drawn (R1, R3, on-hull, on-hull + R3); R2 is missing for
         classes whose anion has no Shannon radius, so it appears in panel b only.
Panel b  Enrichment over each class's own base rate for R2, R3, on-hull and
         on-hull + R3, one row per chemistry class, with bootstrap 95% intervals.
         Classes without R2 are marked "no R2".

Only compounds new to the extended list are plotted (group != clean); the clean
compounds are Figure 4. They still serve as R1-R3 references in the run.

Writes FigureS_extended_classes.pdf/.png and FigureS_extended_classes_metrics.csv.

Usage:
    python analysis_scripts/fig_si_extended_classes.py [INPUT_CSV] [OUTPUT_DIR] [--ehull EV] [--boot N]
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
from matplotlib.lines import Line2D
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]

FONT = 12
GREY = '#666666'
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': FONT, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.8,
})

# Colours match Figure 4 v2.
SEL = [
    ('pass_R1', 'R1', '#56B4E9', 'o'),
    ('pass_R2', 'R2', '#0072B2', 'o'),
    ('pass_R3', 'R3', '#E69F00', 'o'),
    ('onhull', 'on-hull', '#2ECC40', 'o'),
    ('hull_R3', 'on-hull + R3', '#CC79A7', 'D'),
]
PR_SERIES = ['pass_R1', 'pass_R3', 'onhull', 'hull_R3']
DOT_SERIES = ['pass_R2', 'pass_R3', 'onhull', 'hull_R3']
FAMILIES = [('single', 'Single anion'), ('two', 'Two anions')]
CLASS_ORDER = ['oxide', 'halide', 'chalcogenide', 'nitride', 'pnictide', 'silicide',
               'carbide', 'hydride', 'oxyhalide', 'chalcohalide', 'oxychalcogenide',
               'oxynitride', 'nitride halide', 'mixed halide', 'mixed chalcogenide',
               'other mixed-anion', 'mixed with P, As, C, Si or H']


def load(csv_path, ehull):
    df = pd.read_csv(csv_path)
    df = df[df['group'] != 'clean'].reset_index(drop=True)
    df['family'] = np.where(df['model'] == 'ABX', 'single', 'two')
    # "other mixed-anion" covers two different cases: both anions have radii
    # (R2 defined) or one anion has none (R2 undefined). Keep them apart.
    no_r2_mixed = (df['family'] == 'two') & (df['r2_evaluable'] == 0) & \
                  (df['chem_class'] == 'other mixed-anion')
    df['chem_label'] = np.where(no_r2_mixed, 'mixed with P, As, C, Si or H', df['chem_class'])
    df['onhull'] = (df['energy_above_hull'] <= ehull).astype(float)
    df['hull_R3'] = np.where(df['pass_R3'].notna(),
                             ((df['onhull'] == 1) & (df['pass_R3'] == 1)).astype(float), np.nan)
    return df


def boot_stats(sub, col, idx):
    """Precision, recall, enrichment and 95% intervals on the rows where col is defined."""
    s_all = sub[col].to_numpy()
    defined = ~np.isnan(s_all)
    if defined.sum() == 0:
        return None
    y = (sub['icsd_positive'] == 1).to_numpy()
    s = s_all == 1
    def prf(sel, yy, dd):
        tp = (sel & yy & dd).sum(axis=-1)
        kept = (sel & dd).sum(axis=-1)
        npos = (yy & dd).sum(axis=-1)
        # Base rate over the same rows as precision (rows where the selection is defined).
        base = npos / dd.sum(axis=-1)
        with np.errstate(divide='ignore', invalid='ignore'):
            p = tp / kept
            return p, tp / npos, p / base
    p, r, e = prf(s, y, defined)
    pb, rb, eb = prf(s[idx], y[idx], defined[idx])
    q = lambda a: np.nanpercentile(a, [2.5, 97.5]) if np.isfinite(a).any() else (np.nan, np.nan)
    (plo, phi), (rlo, rhi), (elo, ehi) = q(pb), q(rb), q(eb)
    return dict(n=int(len(sub)), n_pos=int(y.sum()), kept=int((s & defined).sum()),
                prec=p, rec=r, enr=e, prec_lo=plo, prec_hi=phi, rec_lo=rlo, rec_hi=rhi,
                enr_lo=elo, enr_hi=ehi)


def style(col):
    return next((lab, c, mk) for cc, lab, c, mk in SEL if cc == col)


def create_figure(df, ehull, n_boot):
    rng = np.random.default_rng(0)
    families = [(f, name) for f, name in FAMILIES if (df['family'] == f).any()]
    order = {c: i for i, c in enumerate(CLASS_ORDER)}
    classes = (df.groupby(['family', 'chem_label']).size().reset_index(name='n'))
    classes['o'] = classes['chem_label'].map(lambda c: order.get(c, len(order)))
    classes = classes.sort_values(['family', 'o'],
                                  key=lambda s: s.map({'single': 0, 'two': 1}) if s.name == 'family' else s)
    rows_out = []

    n_cls = len(classes)
    fig_h = 100 + 7.5 * n_cls + 4 * len(families)
    fig = plt.figure(figsize=(180 / 25.4, fig_h / 25.4))
    top_a = 1 - 18 / fig_h
    bot_a = 1 - 80 / fig_h

    # ------------------------------------------------------------ panel a ---
    ga = gs.GridSpec(1, 2, figure=fig, top=top_a, bottom=bot_a,
                     left=0.10, right=0.82, wspace=0.30)
    for k, (fam, name) in enumerate(families):
        ax = fig.add_subplot(ga[k])
        sub = df[df['family'] == fam].reset_index(drop=True)
        idx = rng.integers(0, len(sub), size=(n_boot, len(sub)))
        base = (sub['icsd_positive'] == 1).mean()
        pts = []
        for col in PR_SERIES:
            lab, c, mk = style(col)
            st = boot_stats(sub, col, idx)
            if st is None or not np.isfinite(st['prec']):
                continue
            rows_out.append({'family': name, 'class': 'all', 'selection': lab, **st})
            ax.errorbar(st['rec'], st['prec'],
                        xerr=[[st['rec'] - st['rec_lo']], [st['rec_hi'] - st['rec']]],
                        yerr=[[st['prec'] - st['prec_lo']], [st['prec_hi'] - st['prec']]],
                        fmt='none', ecolor=c, elinewidth=0.9, zorder=4)
            ax.scatter(st['rec'], st['prec'], s=46, marker=mk, color=c, edgecolor='white',
                       lw=0.9, zorder=5)
            pts.append(st['prec'])
        ax.axhline(base, ls=':', c=GREY, lw=1.0, zorder=2)
        ax.text(0.03, base, f'base rate {base:.2f}', fontsize=FONT - 5, color=GREY, va='bottom')
        ax.set_ylim(max(np.floor((min(pts + [base]) - 0.06) * 10) / 10, 0),
                    min(np.ceil((max(pts) + 0.06) * 10) / 10, 1.0))
        ax.set_xlim(0, 1.0)
        ax.set_title(f'{name}: {len(sub):,} compounds, {int((sub.icsd_positive == 1).sum()):,} in ICSD',
                     fontsize=FONT - 3)
        ax.set_xlabel('Recall', fontsize=FONT - 3)
        if k == 0:
            ax.set_ylabel('Precision', fontsize=FONT - 2)
        ax.tick_params(which='both', direction='in', top=True, right=True, labelsize=FONT - 4)
        ax.minorticks_on()
    handles = [Line2D([], [], marker=style(c)[2], ls='', color=style(c)[1], markersize=6,
                      label=style(c)[0]) for c in PR_SERIES]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(0.835, (top_a + bot_a) / 2),
               frameon=False, fontsize=FONT - 4, handletextpad=0.3, labelspacing=0.9)
    fig.text(0.012, 1 - 3 / fig_h, 'a  Precision and recall by chemical family',
             fontsize=FONT, va='top')

    # ------------------------------------------------------------ panel b ---
    top_b = bot_a - 0.085
    axb = fig.add_axes([0.42, 0.085, 0.555, top_b - 0.085])
    ylabels, ypos, spans, y = [], [], [], 0
    for fam, name in families:
        start = y
        for _, row in classes[classes['family'] == fam].iterrows():
            sub = df[(df['family'] == fam) & (df['chem_label'] == row['chem_label'])].reset_index(drop=True)
            idx = rng.integers(0, len(sub), size=(n_boot, len(sub)))
            npos = int((sub.icsd_positive == 1).sum())
            no_r2 = sub['pass_R2'].isna().all()
            ylabels.append(f"{row['chem_label']}{' (no R2)' if no_r2 else ''}  "
                           f"[{len(sub):,}; {npos:,} in ICSD]")
            ypos.append(y)
            for j, col in enumerate(DOT_SERIES):
                lab, c, mk = style(col)
                st = boot_stats(sub, col, idx) if npos else None
                if st is None or not np.isfinite(st['enr']):
                    continue
                rows_out.append({'family': name, 'class': row['chem_label'], 'selection': lab, **st})
                yy = y + (j - 1.5) * 0.17
                lo = st['enr'] - st['enr_lo'] if np.isfinite(st['enr_lo']) else 0
                hi = st['enr_hi'] - st['enr'] if np.isfinite(st['enr_hi']) else 0
                axb.errorbar(st['enr'], yy, xerr=[[lo], [hi]], fmt='none', ecolor=c,
                             elinewidth=0.9, zorder=3)
                axb.scatter(st['enr'], yy, s=26, marker=mk, color=c, edgecolor='white',
                            lw=0.6, zorder=4)
            y += 1
        spans.append((name, start, y - 1))
        y += 0.6
    axb.axvline(1.0, ls=':', c=GREY, lw=1.0, zorder=1)
    axb.set_yticks(ypos)
    axb.set_yticklabels(ylabels, fontsize=FONT - 4.5)
    axb.set_ylim(y - 0.4, -0.7)
    for k, (name, s, e) in enumerate(spans):
        if k % 2:
            axb.axhspan(s - 0.5, e + 0.5, color='#f2f2f2', zorder=0)
        axb.text(-0.73, (s + e) / 2, name, transform=axb.get_yaxis_transform(),
                 fontsize=FONT - 2, fontweight='bold', va='center', ha='center', rotation=90)
    axb.set_xlabel('Enrichment (precision / class base rate)', fontsize=FONT - 2.5)
    axb.set_xscale('log')
    axb.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
    axb.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axb.set_xticks([0.5, 0.75, 1, 1.5, 2, 3, 5])
    axb.set_xlim(0.5, 7)
    axb.tick_params(which='both', direction='in', top=True, labelsize=FONT - 4)
    dot_handles = [Line2D([], [], marker=style(c)[2], ls='', color=style(c)[1], markersize=5,
                          label=style(c)[0]) for c in DOT_SERIES]
    axb.legend(handles=dot_handles, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=4,
               fontsize=FONT - 4.5, frameon=False, handletextpad=0.3, columnspacing=1.2)
    fig.text(0.012, top_b + 0.03, 'b  Enrichment by chemistry class', fontsize=FONT, va='bottom')
    fig.text(0.5, 0.006,
             f'Compounds outside the clean single-anion set. on-hull: E_hull ≤ {ehull * 1000:g} '
             f'meV/atom. Error bars: bootstrap 95% intervals ({n_boot:,} resamples).\n'
             '[compounds; ICSD-positive]. Enrichment 1 (dotted) = the class base rate. "no R2": the '
             'anion has no Shannon radius.\nZero precision cannot be shown on the log axis '
             '(mixed chalcogenide R2).',
             fontsize=FONT - 5.5, color=GREY, ha='center', va='bottom')
    return fig, pd.DataFrame(rows_out)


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
    pdf = os.path.join(out_dir, 'FigureS_extended_classes.pdf')
    png = os.path.join(out_dir, 'FigureS_extended_classes.png')
    csv_path = os.path.join(out_dir, 'FigureS_extended_classes_metrics.csv')
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    table.to_csv(csv_path, index=False, float_format='%.4f')
    print(f'Saved:\n  {pdf}\n  {png}\n  {csv_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
