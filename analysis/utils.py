import os
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from style import LIPID_ORDER


def load(species, name, table='log2'):
    proc = os.path.join('data', 'processed', species)
    return (pd.read_csv(os.path.join(proc, f'{name}_{table}.csv'), index_col=0),
            pd.read_csv(os.path.join(proc, f'{name}_meta.csv'), index_col=0))


def extract_class(lipid):
    parts = str(lipid).split(' ')
    cls = parts[0].split('(')[0].strip()
    if len(parts) > 1 and parts[1][:2] in ('O-', 'P-'):
        cls = cls + ' ' + parts[1][:2]
    return cls


def carbon_properties(lipids):
    names = pd.Series(lipids, index=lipids)
    out = names.str.extractall(r'(\d+):(\d+)').astype(int).groupby(level=0).sum().reindex(lipids)
    out.columns = ['carbons', 'double_bonds']
    out['contains_dha'] = names.str.contains('22:6')
    out.index.name = 'lipid'
    return out


def group_effects(values, meta, idx, group_col, group_a, control_for):
    data = meta.loc[idx, control_for].copy()
    data['group'] = (meta.loc[idx, group_col] == group_a).astype(float)
    formula = 'y ~ ' + ' + '.join(['group'] + [f'Q("{c}")' for c in control_for])
    fits = [smf.ols(formula, data=data.assign(y=values.loc[idx, col]), missing='raise').fit()
            for col in values.columns]
    return (pd.Series([f.params['group'] for f in fits], index=values.columns),
            pd.Series([f.pvalues['group'] for f in fits], index=values.columns))


def contrast(values, meta, group_col, group_a, group_b, control_for):
    idx_a = values.index.intersection(meta.index[meta[group_col] == group_a])
    idx_b = values.index.intersection(meta.index[meta[group_col] == group_b])
    a, b = values.loc[idx_a], values.loc[idx_b]
    if control_for is None:
        return a, b, a.mean() - b.mean(), stats.ttest_ind(a.values, b.values, axis=0).pvalue
    return (a, b) + group_effects(values, meta, idx_a.append(idx_b), group_col, group_a, control_for)


def volcano_stats(log2, meta, group_col, group_a, group_b, control_for=None, use_clr=False):
    values = log2.subtract(log2.mean(axis=1), axis=0) if use_clr else log2
    a, b, fc, p = contrast(values, meta, group_col, group_a, group_b, control_for)
    floor = pd.concat([a, b]).min(axis=0)
    testable = ((a > floor).sum(axis=0) >= 3) | ((b > floor).sum(axis=0) >= 3)
    res = pd.DataFrame({'fold_change': fc, 'pvalue': p}, index=log2.columns)
    res.loc[~testable, 'pvalue'] = np.nan
    res.index.name = 'lipid'
    res['neg_log10p'] = -np.log10(res['pvalue'])
    res['lipid_class'] = res.index.map(extract_class)
    res['reference_log2_ab'] = log2.mean()
    return res


def class_log2(log2):
    linear = 2 ** log2
    linear.columns = linear.columns.map(extract_class)
    return np.log2(linear.T.groupby(level=0).sum().T)


def class_volcano_stats(log2, meta, group_col, group_a, group_b, control_for=None, use_clr=False):
    classes = class_log2(log2)
    values = classes.subtract(classes.mean(axis=1), axis=0) if use_clr else classes
    _, _, fc, p = contrast(values, meta, group_col, group_a, group_b, control_for)
    out = pd.DataFrame({'mean_fc': fc, 'pvalue': p}, index=classes.columns)
    out.index.name = 'lipid_class'
    return out.loc[sorted(out.index, key=LIPID_ORDER.__getitem__, reverse=True)]


def fdr_cutoff(pvalues, q=0.05):
    p = pvalues.dropna()
    return q * max(multipletests(p, alpha=q, method='fdr_bh')[0].sum(), 1) / len(p)


def format_p(p):
    return f'{p:.2g}' if p >= 0.01 else f'{p:.1e}'