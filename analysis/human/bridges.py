import numpy as np
import pandas as pd
import matplotlib.colors as mcolors
import seaborn as sns
from style import MS_VOLCANO, TISSUE_COLORS, fontsize_b, ms_pt

TISSUE_LABELS = {'brain': 'Brain', 'csf': 'CSF'}


def plot_bridge_scatter(bridges, fluid, ax):
    bridges = bridges[bridges['fluid'] == fluid]
    for (n, pair), color in zip(bridges.groupby('pair'), ['k', '#ad4042']):
        r = np.corrcoef(pair['cohort1'], pair['cohort2'])[0, 1]
        ax.plot(pair['cohort1'], pair['cohort2'], 'o', ms=ms_pt(MS_VOLCANO), mew=0.5, color=color, ls='none',
                zorder=3, mec=mcolors.to_rgba(color, 0.5), mfc=mcolors.to_rgba(color, 0.05),
                label=f'Bridge {n}, r={r:.2f}')
    values = bridges[['cohort1', 'cohort2']].to_numpy()
    pad = 0.04 * (values.max() - values.min())
    ends = [values.min() - pad, values.max() + pad]
    ax.plot(ends, ends, '-', lw=0.8, color='k', zorder=1)
    for shift in (-1, 1):
        ax.plot(ends, [e + shift for e in ends], ':', lw=0.5, color='0.6', zorder=0)
    ax.set_xlim(ends)
    ax.set_ylim(ends)
    ax.set_aspect('equal')
    ax.set_xlabel('Cohort 1, log$_2$ abundance')
    ax.set_ylabel('Cohort 2, log$_2$ abundance')
    ax.set_title(TISSUE_LABELS[fluid])
    ax.legend(loc='upper left', fontsize=fontsize_b, handletextpad=0.3, borderaxespad=0.2, markerscale=1.5)


def plot_bridge_discrepancy(bridges, ax):
    columns = {f'{TISSUE_LABELS[fluid]} bridge {n}': pair['cohort2'] - pair['cohort1']
               for fluid in ('brain', 'csf') for n, pair in bridges[bridges['fluid'] == fluid].groupby('pair')}
    long = pd.concat([pd.DataFrame({'column': name, 'd': d.values}) for name, d in columns.items()])
    sns.violinplot(data=long, x='column', y='d', order=list(columns), hue='column',
                   palette={name: TISSUE_COLORS[name.split()[0]] for name in columns}, width=0.7, linewidth=0.5,
                   linecolor='black', inner='quart', cut=0, legend=False, ax=ax)
    ax.axhline(0, lw=0.5, color='0.4', zorder=0)
    for y in (-2, 2):
        ax.axhline(y, lw=0.5, ls=':', color='0.6', zorder=0)
    for i, d in enumerate(columns.values()):
        q1, q3 = d.quantile([0.25, 0.75])
        ax.annotate(f'median {d.median():+.2f}\nQ1 {q1:+.2f}\nQ3 {q3:+.2f}', xy=(i, d.max()), xytext=(0, 2),
                    textcoords='offset points', ha='center', va='bottom', fontsize=fontsize_b * 0.7, linespacing=1.0)
    ax.set_xticks(range(len(columns)), list(columns), fontsize=fontsize_b, rotation=45, ha='right')
    ax.set_xlim(-0.6, len(columns) - 0.4)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.3 * (hi - lo))
    ax.set_xlabel('')
    ax.set_ylabel('log$_2$(Cohort 2/ Cohort 1)')
    ax.set_title('Bridge discrepancy')