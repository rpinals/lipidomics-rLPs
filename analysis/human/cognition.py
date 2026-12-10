import numpy as np
import pandas as pd
import matplotlib.transforms as mtransforms
from matplotlib.colors import to_rgb
import statsmodels.formula.api as smf
from style import CLASS_COLORS, fontsize_a, fontsize_b
from utils import extract_class


def cognition_effect(x, meta):
    data = pd.DataFrame({'cognition': meta['cogn_global_lv'], 'x': x, 'cohort': meta['cohort']}).dropna()
    for col in ['cognition', 'x']:
        data[col] = (data[col] - data[col].mean()) / data[col].std()
    fit = smf.ols('cognition ~ cohort + x', data=data).fit()
    return fit.params['x'], fit.pvalues['x']


def stars(p):
    return '****' if p < 1e-4 else '***' if p < 1e-3 else '**' if p < 1e-2 else '*' if p < 0.05 else ''


def plot_cognition_associations(log2, meta, ax):
    abundance = (2 ** log2[meta['diagnosis'] == 'Ctrl']).median()
    lipids = abundance.nlargest(10).sort_values().index
    effects = pd.DataFrame([cognition_effect(log2[lipid], meta) for lipid in lipids] +
                           [cognition_effect(meta['amyloid'], meta)], index=list(lipids) + ['Amyloid'],
                           columns=['beta', 'pvalue'])
    colors = [CLASS_COLORS[extract_class(c)] for c in lipids] + ['#444444']
    y = np.arange(len(effects))
    ax.barh(y, effects['beta'].abs(), color=colors, height=0.85)
    ax.set_yticks(y, effects.index, fontsize=fontsize_b)
    ax.set_xlabel(r'$|\beta|$ (standardized)')
    ax.set_title('Global Cognition Function', fontsize=fontsize_a, loc='left')
    shift = mtransforms.ScaledTranslation(0, -1.5 / 72, ax.figure.dpi_scale_trans)
    for yi, (beta, p, color) in enumerate(zip(effects['beta'], effects['pvalue'], colors)):
        ax.text(abs(beta) + 0.002, yi, stars(p), va='center', ha='left', fontsize=6, transform=ax.transData + shift)
        r, g, b = to_rgb(color)
        ax.text(0.05, yi, '+' if beta > 0 else '−', va='center', ha='center', fontsize=fontsize_b,
                color='white' if 0.299 * r + 0.587 * g + 0.114 * b < 0.45 else 'black')
    ax.set_xlim(0, effects['beta'].abs().max() * 1.2)