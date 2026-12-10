import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
from scipy import stats
from style import CLASS_COLORS, MS_VOLCANO, TISSUE_COLORS, fontsize_a, fontsize_b
from utils import extract_class, volcano_stats

FORMULATION = {'Cholesterol': 'cholesterol', 'PC 16:0;0_18:1;0': 'POPC', 'PE 16:0;0_18:1;0': 'POPE',
               'PE 18:0;0_18:1;0': 'SOPE'}
RING = '#9e2063'
CE_SPECIES = ['CE 16:0;0', 'CE 16:1;0', 'CE 18:0;0', 'CE 18:1;0', 'CE 18:2;0', 'CE 20:4;0']


def class_fractions(log2):
    totals = (2 ** log2).T.groupby(extract_class).sum().T.median()
    return totals / totals.sum()


def plot_class_distribution(brain_log2, csf_log2, serum_log2, ax):
    fractions = pd.DataFrame({'Serum': class_fractions(serum_log2), 'CSF': class_fractions(csf_log2),
                              'Brain': class_fractions(brain_log2)}).fillna(0).sort_index()
    fractions = fractions.sort_values('CSF', ascending=False, kind='stable') * 100
    bar_h, gap = 0.24, 0.7
    y = np.arange(3) * (bar_h + gap)
    lefts = np.zeros(3)
    for cls, widths in fractions.iterrows():
        widths = widths.to_numpy()
        ax.barh(y, widths, left=lefts, color=CLASS_COLORS[cls], height=bar_h, lw=0.2)
        for yi, width in enumerate(widths):
            if width >= 2.6:
                ax.text(lefts[yi] + width / 2, y[yi] + bar_h / 2 + 0.05, cls, ha='center', va='bottom',
                        fontsize=fontsize_b, clip_on=False)
        lefts += widths

    for yi, row_y in enumerate(y):
        base = row_y - bar_h / 2 - 0.1
        ax.hlines(base, 0, 100, colors='black', lw=0.5)
        ax.vlines(range(0, 101, 10), base - 0.08, base, colors='black', lw=0.5)
        if yi == 0:
            for x in range(0, 101, 10):
                ax.text(x, base - 0.11, str(x), ha='center', va='top', fontsize=fontsize_b)
    ax.set_yticks(y, list(fractions))
    ax.set_xlabel('Fractional Abundance (%)')
    ax.set_xlim(0, 100)
    ax.set_xticks([])
    margin = (3.2 - 3 * bar_h - 2 * gap) / 2
    ax.set_ylim(y[0] - bar_h / 2 - margin, y[-1] + bar_h / 2 + margin)
    ax.tick_params(top=False, bottom=False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def plot_rank_abundance(log2, meta, ax):
    vdf = volcano_stats(log2, meta, 'diagnosis', 'AD', 'Ctrl', control_for=['cohort'])
    d = pd.DataFrame({'lipid': vdf.index, 'fc': vdf['fold_change'].values})
    d['pmol'] = (2 ** log2)[meta['diagnosis'] == 'Ctrl'].median()[d['lipid']].values
    d = d.sort_values('pmol', ascending=False).reset_index(drop=True)
    d['rank'] = np.arange(1, len(d) + 1)
    d['is_formulation'] = d['lipid'].isin(FORMULATION)
    d['name'] = [FORMULATION[x] if x in FORMULATION else x.replace(';0', '') for x in d['lipid']]

    vmax = float(np.nanpercentile(np.abs(d['fc']), 98))
    points = ax.scatter(d['rank'], d['pmol'], c=d['fc'], cmap='RdBu_r', norm=TwoSlopeNorm(0, -vmax, vmax),
                        s=MS_VOLCANO, linewidths=0, alpha=0.9)
    formulation = d[d['is_formulation']]
    ax.scatter(formulation['rank'], formulation['pmol'], s=MS_VOLCANO * 4, facecolors='none', edgecolors=RING,
               linewidths=0.7, zorder=5)
    ax.set_yscale('log')
    ax.set_ylim(top=3e4)

    def label(row, x, y):
        ax.plot([row['rank'], x], [row['pmol'], y], lw=0.3, color='#888888', zorder=1)
        ax.text(x, y, f' {row["name"]}', fontsize=fontsize_b, color=RING if row['is_formulation'] else '#2b2b2b',
                ha='left', va='center')

    for x, y, (_, row) in zip(np.linspace(45, 220, 10), np.geomspace(1.5e4, 5.0, 10), d.head(10).iterrows()):
        label(row, x, y)
    tails = {'SOPE': (16, 0.025), 'POPE': (36, 0.12)}
    for _, row in formulation[formulation['rank'] > 10].iterrows():
        label(row, *tails[row['name']])

    ax.tick_params(which='minor', length=1)
    ax.set_xlabel('Abundance Rank')
    ax.set_ylabel('Abundance (pmol)')
    ax.set_title('Ctrl CSF', fontsize=fontsize_a, pad=3)
    cax = ax.inset_axes([1 + 0.05 / 2.03, 0, 0.05 / 2.03, 0.40])
    cb = ax.figure.colorbar(points, cax=cax)
    cb.locator = MaxNLocator(3)
    cb.update_ticks()
    cb.ax.tick_params(labelsize=fontsize_b, length=1.5, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    return cax.set_title('AD vs. Ctrl\n' r'log$_2$FC', fontsize=fontsize_b, pad=2, loc='left')


def plot_ce_composition(serum_log2, csf_log2, serum_meta, csf_meta, ax):
    x = np.arange(len(CE_SPECIES))
    for offset, (name, log2, meta) in zip((-0.11, 0.11), (('CSF', csf_log2, csf_meta), ('Serum', serum_log2, serum_meta))):
        linear = 2 ** log2.loc[log2.index.intersection(meta.index[meta['diagnosis'] == 'Ctrl'])]
        ce = linear[[c for c in linear.columns if extract_class(c) == 'CE']]
        fractions = ce[[c for c in CE_SPECIES if c in ce.columns]].div(ce.sum(axis=1), axis=0) * 100
        ci = fractions.apply(lambda s: stats.t.ppf(0.975, df=len(s) - 1) * stats.sem(s))
        ax.errorbar(x + offset, fractions.mean().reindex(CE_SPECIES).values, yerr=ci.reindex(CE_SPECIES).values,
                    fmt='o', ms=2.8, mew=0, lw=0.5, capsize=0, ecolor=TISSUE_COLORS[name], color=TISSUE_COLORS[name],
                    label=name)
    ax.set_xticks(x, [s[:-2] for s in CE_SPECIES], fontsize=fontsize_b, rotation=45, ha='right')
    ax.set_ylabel('Fractional Abundance\n(% of total CEs)')
    ax.set_ylim(bottom=-5)
    ax.legend(frameon=True)