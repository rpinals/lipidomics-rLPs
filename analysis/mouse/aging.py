import numpy as np
import pandas as pd
import matplotlib
import seaborn as sns
from scipy import stats
from scipy.stats import gaussian_kde
from style import GENO_COLORS, MS_SERIES, MS_VOLCANO, PVAL_THRESH, fontsize_a, fontsize_b, ms_pt
from utils import extract_class, carbon_properties
from volcano import plot_volcano
from layout import after_layout


def aging_effects(log2, meta):
    old, young = log2[meta['age'] == 12], log2[meta['age'] == 3]
    return pd.DataFrame({'fc': old.mean() - young.mean(), 'pvalue': stats.ttest_ind(old.values, young.values, axis=0).pvalue},
                        index=log2.columns)


def plot_by_double_bonds(ax, effects, key_size):
    effects = effects.join(carbon_properties(effects.index))
    carbons = sorted(effects['carbons'].unique())
    cmap = matplotlib.colormaps['magma_r']
    for i, carbon in enumerate(carbons, start=1):
        sel = effects[effects['carbons'] == carbon]
        color = cmap(i / (len(carbons) + 1))
        for x, y, p in zip(sel['double_bonds'], sel['fc'], sel['pvalue']):
            ax.plot([x], [y], 'o', markersize=ms_pt(MS_SERIES), color=color, alpha=0.8 if p < PVAL_THRESH else 0.2)
        ax.plot([-5], [0], 'o', label=carbon, markersize=key_size, color=color)
    return effects['double_bonds'].max()


def plot_tg_aging_by_double_bonds(log2, meta, ax):
    tg = [c for c in log2.columns if extract_class(c) == 'TG']
    max_bonds = plot_by_double_bonds(ax, aging_effects(log2[tg], meta), key_size=1.5)
    ax.plot([-0.4, max_bonds + 0.4], [0, 0], '--', color='0.5')
    ax.set_xlim([-0.4, max_bonds + 0.4])
    ax.set_xticks(range(0, max_bonds + 1, 2))
    ax.set_xlabel('TG - Number of Double Bonds', fontsize=fontsize_a)
    ax.set_ylabel('log$_2$(Fold-Change)', fontsize=fontsize_a)
    ax.set_title('Brain: Aged vs. Young', fontsize=fontsize_a)
    legend = ax.legend(ncol=2, loc='upper right', title='Num. C', fontsize=fontsize_b * 0.7,
                       title_fontsize=fontsize_b * 0.7, frameon=True, framealpha=0.5, labelspacing=0.3,
                       handletextpad=0.3, columnspacing=0.6, borderpad=0.3)
    legend.get_frame().set_linewidth(0.5)


def plot_ce_aging_by_double_bonds(log2, meta, fig, cell):
    grid = cell.subgridspec(3, 2, width_ratios=[1, 4])
    axes = np.empty((3, 2), dtype=object)
    axes[0, 0] = fig.add_subplot(grid[0, 0])
    axes[0, 1] = fig.add_subplot(grid[0, 1], sharey=axes[0, 0])
    for j in (1, 2):
        axes[j, 0] = fig.add_subplot(grid[j, 0], sharex=axes[0, 0], sharey=axes[0, 0])
        axes[j, 1] = fig.add_subplot(grid[j, 1], sharex=axes[0, 1], sharey=axes[0, 0])
    ce = [c for c in log2.columns if extract_class(c) == 'CE']
    for j, genotype in enumerate(['E2', 'E3', 'E4']):
        sub = meta[meta['genotype'] == genotype]
        effects = aging_effects(log2.loc[sub.index, ce + ['Cholesterol']], sub)
        max_bonds = plot_by_double_bonds(axes[j, 1], effects.loc[ce], key_size=ms_pt(MS_SERIES))
        axes[j, 1].plot([-0.4, max_bonds + 2], [0, 0], '--', color='0.5')
        cholesterol = effects.loc['Cholesterol']
        axes[j, 0].plot([0], [cholesterol['fc']], 'o', markersize=ms_pt(MS_SERIES),
                        color=matplotlib.colormaps['magma_r'](1.0),
                        alpha=0.8 if cholesterol['pvalue'] < PVAL_THRESH else 0.2)
        axes[j, 0].plot([-0.4, 0.4], [0, 0], '--', color='0.5')
        axes[j, 0].set_ylabel('APO' + genotype, fontstyle='italic', fontsize=fontsize_a)
        axes[j, 1].set_xlim([-0.4, 6.5])
        axes[j, 0].set_xlim([-0.2, 0.2])
        axes[j, 0].set_xticks([0], ['Chol'], fontsize=fontsize_b)
    axes[-1, 1].set_xlabel('CE - Number of Double Bonds', fontsize=fontsize_a)
    axes[0, 1].set_title('CSF: Aged vs. Young log$_2$(Fold Change)', fontsize=fontsize_a)
    for j in range(2):
        axes[j, 0].tick_params(labelbottom=False)
        axes[j, 1].tick_params(labelbottom=False)
    for j in range(3):
        axes[j, 1].tick_params(labelleft=False)
    axes[1, 1].legend(ncol=1, loc='center left', bbox_to_anchor=(1.05, 0.5), title='Num. C', fontsize=fontsize_b,
                      title_fontsize=fontsize_b, frameon=True, framealpha=0.5, labelspacing=0.3, handletextpad=0.3)
    axes[0, 0].set_ylim([-1.6, 3.2])

    def center_title():
        middle = (axes[0, 0].get_window_extent().x0 + axes[0, 1].get_window_extent().x1) / 2
        axes[0, 1].title.set_x(axes[0, 1].transAxes.inverted().transform((middle, 0))[0])

    after_layout(axes[0, 0], center_title)
    return axes[0, 0]


def aging_fold_change(log2, meta, genotype):
    sub = meta[meta['genotype'] == genotype]
    log2 = log2.loc[log2.index.intersection(sub.index)]
    return log2.loc[sub.index[sub['age'] == 12]].mean() - log2.loc[sub.index[sub['age'] == 3]].mean()


def plot_csf_vs_brain_aging(brain_log2, csf_log2, brain_meta, csf_meta, ax):
    kde_x, kde_y = ax.inset_axes([0, 1, 1, 0.25]), ax.inset_axes([1, 0, 0.25, 1])
    changes = {}
    for genotype in ['E2', 'E3', 'E4']:
        brain = aging_fold_change(brain_log2, brain_meta, genotype)
        csf = aging_fold_change(csf_log2, csf_meta, genotype)
        shared = brain.index.intersection(csf.index)
        changes[genotype] = brain[shared], csf[shared]
        ax.scatter(brain[shared], csf[shared], facecolors=GENO_COLORS[genotype], s=MS_VOLCANO, alpha=0.4, lw=0.2,
                   edgecolors='white', label=f'\\textit{{APOE{genotype[-1]}}}')
    ax.axhline(0, color='gray', lw=0.5, ls='--')
    ax.axvline(0, color='gray', lw=0.5, ls='--')
    ax.set_xlabel('Brain log$_2$(Fold-Change)\nAged vs. Young')
    ax.set_ylabel('CSF log$_2$(Fold-Change)\nAged vs. Young')
    legend = ax.legend(fontsize=fontsize_b, frameon=True, labelspacing=0.3, framealpha=1, edgecolor='gray')
    legend.get_frame().set_linewidth(0.5)
    for text in legend.get_texts():
        text.set_usetex(True)
    for genotype, (brain, csf) in changes.items():
        color = GENO_COLORS[genotype]
        sns.kdeplot(x=brain, ax=kde_x, color=color, fill=True, alpha=0.2, linewidth=0.5)
        sns.kdeplot(y=csf, ax=kde_y, color=color, fill=True, alpha=0.2, linewidth=0.5)
        grid = np.linspace(csf.min(), csf.max(), 300)
        peak = float(grid[np.argmax(gaussian_kde(csf)(grid))])
        kde_y.text(1.05, peak + (0.5 if genotype == 'E2' else 0.0), f'\\textit{{APOE{genotype[-1]}}}',
                   transform=kde_y.get_yaxis_transform(), color=color, fontsize=fontsize_b, va='center', ha='left',
                   clip_on=False, usetex=True)
    kde_x.set_xlim(ax.get_xlim())
    kde_x.axis('off')
    kde_y.set_ylim(ax.get_ylim())
    kde_y.axis('off')
    ax.set_box_aspect(1)


def plot_csf_aging_volcanoes(log2, meta, axes):
    for ax, genotype in zip(axes, ['E3', 'E4']):
        plot_volcano(log2, meta[meta['genotype'] == genotype], 'age', 12, 3, ax, f'\\textit{{APOE{genotype[-1]}}}',
                     xlim=(-4.2, 3.9), ylim=(-0.2, 3.9))
    axes[1].set_ylabel('')
    axes[1].tick_params(labelleft=False)
    axes[0].set_title('CSF: 12 mo vs. 3 mo\n', loc='right', x=1.0, ha='center', fontsize=fontsize_a, usetex=True)