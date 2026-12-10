import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.formula.api as smf
from scipy import stats
from style import CLASS_COLORS, LIPID_ORDER, MS_VOLCANO, fontsize_a, fontsize_b
from utils import class_volcano_stats, class_log2
from layout import spread_labels


def plot_class_ad_vs_apoe_effects(log2, meta, ax, title, use_clr=False):
    x = class_volcano_stats(log2, meta, 'diagnosis', 'AD', 'Ctrl', ['cohort'], use_clr)['mean_fc']
    y = class_volcano_stats(log2, meta, 'genotype', 'E34', 'E33', ['cohort'], use_clr)['mean_fc'][x.index]
    for cls in sorted(x.index):
        ax.scatter(x[[cls]], y[[cls]], color=CLASS_COLORS[cls], s=4 * MS_VOLCANO, alpha=1, lw=0)
    ax.axvline(0, color='gray', lw=0.7, ls='--', zorder=0)
    ax.axhline(0, color='gray', lw=0.7, ls='--', zorder=0)

    fit = stats.linregress(x, y)
    ends = np.array([x.min(), x.max()])
    ax.plot(ends, fit.intercept + fit.slope * ends, color='0.5', lw=0.8, alpha=0.7, zorder=-1)
    for get, set_ in ((ax.get_xlim, ax.set_xlim), (ax.get_ylim, ax.set_ylim)):
        lo, hi = get()
        set_(lo - 0.025, hi + 0.025)
    fit_text = ax.annotate(f'slope = {fit.slope:.2f}\nr = {fit.rvalue:.2f}\np = {fit.pvalue:.1e}', xy=(0.90, 0.04),
                           xycoords='axes fraction', ha='right', va='bottom', fontsize=fontsize_b)
    labels = [ax.text(x[cls], y[cls], cls, fontsize=fontsize_b * 0.8) for cls in x.index]
    spread_labels(ax, labels, x.values, y.values, objects=[fit_text], expand=(1.5, 2.0), force_text=(0.5, 0.8),
                  max_move=None)

    unit = r'$\Delta$CLR$_2$' if use_clr else 'log$_2$(Fold-Change)'
    ax.set_xlabel(f'AD vs. Ctrl\n{unit}')
    ax.set_ylabel(f'APOE3/4 vs. APOE3/3\n{unit}')
    ax.set_title(title, usetex=True)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(plt.MaxNLocator(3, steps=[1, 2, 2.5, 5, 10], min_n_ticks=3))


def stars(p):
    return '⁎⁎⁎⁎' if p <= 1e-4 else '⁎⁎⁎' if p <= 1e-3 else '⁎⁎' if p <= 1e-2 else '⁎' if p <= 0.05 else ''


def plot_class_covariate_heatmap(log2, meta, ax):
    design = pd.DataFrame({'ad': (meta['diagnosis'] == 'AD').astype(int),
                           'apoe34': (meta['genotype'] == 'E34').astype(int),
                           'female': (meta['sex'] == 'F').astype(int), 'cohort': meta['cohort']})
    classes = class_log2(log2)
    fits = {cls: smf.ols('y ~ ad + apoe34 + female + Q("cohort")', data=design.assign(y=classes[cls]),
                         missing='raise').fit() for cls in sorted(classes.columns, key=LIPID_ORDER.__getitem__)}
    terms = ['ad', 'apoe34', 'female']
    betas = pd.DataFrame({cls: fit.params[terms] for cls, fit in fits.items()})
    pvalues = pd.DataFrame({cls: fit.pvalues[terms] for cls, fit in fits.items()})
    betas.index = ['AD', r'\textit{APOE34}', 'Female']

    sns.heatmap(betas, linewidth=0.2, annot=pvalues.map(stars), fmt='', xticklabels=True, yticklabels=True, ax=ax,
                annot_kws={'ha': 'center', 'va': 'center', 'fontfamily': 'serif', 'fontsize': fontsize_b},
                cmap='vlag', center=0, cbar_kws={'ticks': [-1, 0, 1]}, vmax=1, vmin=-1)
    cbar = ax.collections[0].colorbar.ax
    cbar.tick_params(labelsize=fontsize_b)
    cbar.set_ylabel('Regression Coef.', fontsize=fontsize_a)
    ax.set_xticks(ax.get_xticks(), ax.get_xticklabels(), rotation=90, fontsize=fontsize_b)
    ax.set_yticks(ax.get_yticks(), ax.get_yticklabels(), fontsize=fontsize_b, rotation=0)
    for t in ax.get_yticklabels():
        t.set_usetex(True)