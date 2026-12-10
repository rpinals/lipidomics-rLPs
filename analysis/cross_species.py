import re
import numpy as np
from scipy import stats
from style import CLASS_COLORS, MS_VOLCANO, PVAL_THRESH, fontsize_a, fontsize_b
from utils import volcano_stats, format_p
from layout import spread_labels

MOUSE_CONTRASTS = [('age', 12, 3, None, 'Human brain: AD vs. Ctrl\nMouse brain: 12mo vs. 3mo'),
                   ('genotype', 'E4', 'E3', 3,
                    'Human brain: AD vs. Ctrl\nMouse brain: \\textit{APOE4} vs. \\textit{APOE3}, 3mo')]


def species_key(name):
    name = re.sub(r'_[AB]$', '', str(name).split(' or ')[-1])
    chains = list(re.finditer(r'(\d+):(\d+)', name))
    if not chains:
        return name.strip()
    return (f'{name[:chains[0].start()]}{sum(int(m.group(1)) for m in chains)}'
            f':{sum(int(m.group(2)) for m in chains)}')


def pool_species(log2):
    linear = 2.0 ** log2
    linear.columns = [species_key(c) for c in linear.columns]
    return np.log2(linear.T.groupby(level=0).sum().T)


def plot_human_vs_mouse_brain(human_log2, human_meta, mouse_log2, mouse_meta, axes):
    human = volcano_stats(pool_species(human_log2), human_meta, 'diagnosis', 'AD', 'Ctrl', control_for=['cohort'],
                          use_clr=True).sort_values('fold_change', ascending=False)
    for ax, (column, level_a, level_b, age, title) in zip(axes, MOUSE_CONTRASTS):
        meta = mouse_meta if age is None else mouse_meta[mouse_meta['age'] == age]
        mouse = volcano_stats(pool_species(mouse_log2.loc[meta.index]), meta, column, level_a, level_b, use_clr=True)
        d = human.assign(mouse_fc=mouse['fold_change'].reindex(human.index).to_numpy(),
                         mouse_p=mouse['pvalue'].reindex(human.index).to_numpy()).dropna(subset=['fold_change',
                                                                                                  'mouse_fc'])
        d['human_hit'] = d['pvalue'] < PVAL_THRESH
        d['mouse_hit'] = d['mouse_p'] < PVAL_THRESH
        d['both'] = d['human_hit'] & d['mouse_hit'] & (np.sign(d['fold_change']) == np.sign(d['mouse_fc']))

        ax.axhline(0, color='0.85', lw=0.5, zorder=0)
        ax.axvline(0, color='0.85', lw=0.5, zorder=0)
        for cls, sub in d.groupby('lipid_class'):
            color = CLASS_COLORS[cls]
            for human_hit, marker in ((True, dict(color=color, lw=0)),
                                      (False, dict(facecolors='none', edgecolors=color, lw=0.5))):
                for mouse_hit, z in ((True, 3), (False, 2)):
                    pick = (sub['human_hit'] == human_hit) & (sub['mouse_hit'] == mouse_hit)
                    if pick.any():
                        ax.scatter(sub.loc[pick, 'fold_change'], sub.loc[pick, 'mouse_fc'], s=MS_VOLCANO,
                                   alpha=0.95 if mouse_hit and human_hit else 0.2, zorder=z, **marker)
        rho, p = stats.spearmanr(d['fold_change'], d['mouse_fc'])
        ax.set_title(title, fontsize=fontsize_a, usetex=True)
        stat_text = ax.annotate(f'$\\rho$ = {rho:.2f}\np = {format_p(p)}', xy=(0.96, 0.04), xycoords='axes fraction',
                                ha='right', va='bottom', fontsize=fontsize_b)
        both = d[d['both']]
        names = [ax.text(row['fold_change'], row['mouse_fc'], lipid, fontsize=3.5, color='0.25')
                 for lipid, row in both.iterrows()]
        spread_labels(ax, names, d['fold_change'].values, d['mouse_fc'].values, objects=[stat_text])
        ax.set_xlabel(r'Human $\Delta$CLR$_2$')
    axes[0].set_ylabel(r'Mouse $\Delta$CLR$_2$')
    axes[1].tick_params(labelleft=False)