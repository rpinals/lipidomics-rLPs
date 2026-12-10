import numpy as np
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from style import CLASS_COLORS, MS_VOLCANO, PVAL_THRESH, fontsize_b
from utils import volcano_stats, class_volcano_stats, fdr_cutoff
from layout import after_layout, spread_labels


def draw_volcano(vdf, ax, n_labels, title, sizes=None):
    for cls, grp in vdf.groupby('lipid_class'):
        sig = (grp['pvalue'] < PVAL_THRESH).values
        for mask, alpha in ((~sig, 0.4), (sig, 1)):
            ax.scatter(grp['fold_change'][mask], grp['neg_log10p'][mask], color=CLASS_COLORS[cls], alpha=alpha, lw=0,
                       s=MS_VOLCANO if sizes is None else sizes[grp.index][mask])
    top = vdf[vdf['pvalue'] < PVAL_THRESH]
    top = (top['fold_change'].abs() * top['neg_log10p']).nlargest(n_labels).index
    labels = [ax.text(vdf.loc[lipid, 'fold_change'], vdf.loc[lipid, 'neg_log10p'], lipid.replace(';0', ''),
                      fontsize=fontsize_b * 0.8) for lipid in top]
    ax.axhline(-np.log10(PVAL_THRESH), color='gray', lw=0.7, ls='--')
    ax.axhline(-np.log10(fdr_cutoff(vdf['pvalue'])), color='gray', lw=0.7, ls=':')
    ax.axvline(0, color='gray', lw=0.7, ls='--')
    ax.set_title(title, usetex=True)
    ax.set_ylabel('-log$_{10}$(p-value)')
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:.1f}'))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:.1f}'))
    return labels


def spread_volcano_labels(vdf, ax, labels):
    tested = vdf.dropna(subset=['neg_log10p'])
    spread_labels(ax, labels, tested['fold_change'].values, tested['neg_log10p'].values)


def plot_volcano(log2, meta, group_col, group_a, group_b, ax, title, n_labels=5, xlim=None, ylim=None):
    vdf = volcano_stats(log2, meta, group_col, group_a, group_b)
    labels = draw_volcano(vdf, ax, n_labels, title)
    ax.set_xlabel('log$_2$(Fold-Change)')
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)
    spread_volcano_labels(vdf, ax, labels)


def center_label(ax, ax_bars):
    pos, pos_bars = ax.get_position(), ax_bars.get_position()
    ax.xaxis.label.set_x((0.5 * (pos.x0 + pos_bars.x1) - pos.x0) / pos.width)


def plot_volcano_with_class_bars(log2, meta, group_col, group_a, group_b, ax, ax_bars, title, n_labels=5,
                                 control_for=None, use_clr=False, xmax=None, end_ticks=False):
    log2 = log2[log2.index.isin(meta.index)]
    vdf = volcano_stats(log2, meta, group_col, group_a, group_b, control_for, use_clr)
    abundance = vdf['reference_log2_ab']
    sizes = 0.5 + (3 * MS_VOLCANO - 1) * (abundance - abundance.min()) / (abundance.max() - abundance.min())
    labels = draw_volcano(vdf, ax, n_labels, title, sizes)
    if xmax is not None:
        ax.set_xlim(right=xmax)

    cdf = class_volcano_stats(log2, meta, group_col, group_a, group_b, control_for, use_clr)
    cdf = cdf.rename({'Cholesterol': 'Chol'})
    y = np.arange(len(cdf))
    ax_bars.barh(y, cdf['mean_fc'], color=[CLASS_COLORS[c] for c in cdf.index], height=0.92, lw=0)
    ax_bars.axvline(0, color='black', lw=0.6)
    ax_bars.set_yticks(y, cdf.index, fontsize=fontsize_b * 0.8)
    ax_bars.set_ylim(-0.7, len(cdf) - 0.3)
    ax_bars.tick_params(axis='y', length=0)
    ax_bars.yaxis.set_label_position('right')
    ax_bars.yaxis.tick_right()
    ax.set_xlabel(r'$\Delta$CLR$_2$' if use_clr else 'log$_2$(Fold-Change)')
    center_label(ax, ax_bars)
    after_layout(ax, lambda: center_label(ax, ax_bars))

    star_x = np.nanmax(np.abs(cdf['mean_fc'])) * (1 if np.nanmean(cdf['mean_fc']) >= 0 else -1) * 0.33
    shift = mtransforms.ScaledTranslation(0, -1.75 / 72, ax_bars.figure.dpi_scale_trans)
    for yi, p in enumerate(cdf['pvalue']):
        star = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        if star:
            ax_bars.text(star_x, yi, star, va='center', ha='center', fontsize=6, transform=ax_bars.transData + shift)

    if end_ticks:
        lo, hi = ax_bars.get_xlim()
        ticks = []
        for end in (lo, hi):
            if abs(end) < 0.15 * (hi - lo):
                ticks.append(0)
            else:
                e = 10 ** np.floor(np.log10(abs(end)))
                ticks.append(np.trunc(end / e) * e)
        ax_bars.set_xticks(ticks)
    spread_volcano_labels(vdf, ax, labels)