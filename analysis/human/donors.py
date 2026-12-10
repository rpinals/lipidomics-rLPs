import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from style import SEX_GENO_COLORS, fontsize_b

GROUPS = ['F_E33', 'F_E34', 'M_E33', 'M_E34']
TESTS = {'diagnosis': ('AD vs. Ctrl', 'AD', 'Ctrl'),
         'genotype': ('\\textit{APOE3/3} vs. \\textit{APOE3/4}', 'E33', 'E34')}


def plot_donor_measure(donors, column, ylabel, ax, tests=('genotype',), tick_spacing=None):
    donors = donors.assign(sex_genotype=donors['sex'] + '_' + donors['genotype'])
    kw = dict(data=donors, x='diagnosis', y=column, hue='sex_genotype', order=['Ctrl', 'AD'], hue_order=GROUPS,
              palette=SEX_GENO_COLORS, ax=ax)
    sns.boxplot(width=0.7, linewidth=0.5, fliersize=0, linecolor='black', **kw)
    n_boxes = len(ax.collections)
    np.random.seed(0)
    sns.stripplot(jitter=0.35, size=1.5, alpha=1, linewidth=0.3, edgecolor='black', dodge=True, **kw)
    for coll in ax.collections[n_boxes:]:
        xy = coll.get_offsets().copy()
        tick = xy[:, 0].round()
        xy[:, 0] = tick + (xy[:, 0] - tick) * 0.7 / 0.8
        coll.set_offsets(xy)
    ax.get_legend().remove()
    ax.set_xticks([0, 1], ['Ctrl', 'AD'])
    ax.set_xlabel('')
    ax.set_ylabel(ylabel)
    if tick_spacing is not None:
        ax.yaxis.set_major_locator(plt.MultipleLocator(tick_spacing))
    lines = []
    for test in tests:
        label, a, b = TESTS[test]
        p = stats.mannwhitneyu(donors.loc[donors[test] == a, column], donors.loc[donors[test] == b, column]).pvalue
        lines.append(f'{label}: \\textit{{p}} = {p:.2f}')
    ax.annotate('\n'.join(lines), xy=(0.5, 1), xycoords='axes fraction', xytext=(0, 2), textcoords='offset points',
                ha='center', va='bottom', fontsize=fontsize_b, usetex=True)


def add_donor_group_legend(ax, x, y):
    names = {'F': 'Female', 'M': 'Male'}
    handles = [mpatches.Patch(facecolor=SEX_GENO_COLORS[g],
                              label=f'{names[g[0]]} \\textit{{APOE{g[3]}/{g[4]}}}') for g in GROUPS]
    legend = ax.legend(handles=handles, loc='lower center', ncol=4, borderaxespad=0, bbox_to_anchor=(x, y),
                       bbox_transform=ax.figure.transFigure)
    for text in legend.get_texts():
        text.set_usetex(True)