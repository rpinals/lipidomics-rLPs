import numpy as np
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.lines import Line2D
import seaborn as sns
from scipy import stats
from style import LIPID_ORDER, MS_VOLCANO, PVAL_THRESH, fontsize_a, fontsize_b, ms_pt
from utils import volcano_stats, carbon_properties
from layout import after_layout


def ad_effects(log2, meta):
    vdf = volcano_stats(log2, meta, 'diagnosis', 'AD', 'Ctrl', control_for=['cohort'], use_clr=True)
    return vdf.rename(columns={'fold_change': 'beta'}).join(carbon_properties(vdf.index))


def dha_key():
    return [Line2D([], [], ls='', marker='o', ms=ms_pt(MS_VOLCANO), mfc='k', mec='red', mew=0.6, label='DHA'),
            Line2D([], [], ls='', marker='o', ms=ms_pt(MS_VOLCANO), mfc='k', mec='none', label='non-DHA')]


def add_fit(ax, x, y):
    fit = stats.linregress(x, y)
    if fit.pvalue < PVAL_THRESH:
        ends = np.array([x.min(), x.max()])
        ax.plot(ends, fit.intercept + fit.slope * ends, color='0.5', lw=0.8, alpha=0.7, zorder=0)
        ax.annotate(f'p = {fit.pvalue:.2g}', xy=(0.97, 0.95), xycoords='axes fraction', ha='right', va='top',
                    fontsize=fontsize_b)


def layers(df):
    sig = (df['pvalue'] < PVAL_THRESH).values
    dha = df['contains_dha'].values.astype(bool)
    return ((~sig & ~dha, 0.1, 0), (sig & ~dha, 1, 0), (~sig & dha, 0.1, 0.6), (sig & dha, 1, 0.6))


def plot_ad_effect_by_double_bonds(log2, meta, ax, title):
    df = ad_effects(log2, meta).dropna(subset=['double_bonds', 'beta'])
    x = df['double_bonds'] + np.random.default_rng(0).uniform(-0.15, 0.15, len(df))
    lo, hi = (round(i / 10) * 10 for i in np.percentile(df['carbons'], [10, 90]))
    norm = plt.Normalize(lo, hi)
    for mask, alpha, lw in layers(df):
        ax.scatter(x[mask], df['beta'][mask], c=df['carbons'][mask], cmap='viridis_r', norm=norm, s=MS_VOLCANO,
                   alpha=alpha, edgecolors='red', linewidths=lw)
    ax.axhline(0, color='gray', lw=0.7, ls='--')
    add_fit(ax, df['double_bonds'], df['beta'])

    raise_ = mtransforms.ScaledTranslation(0, 8 / 72, ax.figure.dpi_scale_trans)
    cax = ax.inset_axes([1.07, 0.0, 0.05, 0.5], transform=ax.transAxes + raise_)
    cb = ax.figure.colorbar(plt.cm.ScalarMappable(norm=norm, cmap='viridis_r'), cax=cax, extend='both')
    cb.set_ticks([lo, (lo + hi) / 2, hi], labels=[f'{t:.0f}' for t in (lo, (lo + hi) / 2, hi)])
    cb.ax.tick_params(labelsize=fontsize_b, length=1.5)
    cb.outline.set_linewidth(0.4)
    cax.annotate(f"{df['carbons'].min():.0f}", xy=(0.5, 0), xycoords='axes fraction', xytext=(0, -8),
                 textcoords='offset points', ha='center', va='baseline', fontsize=fontsize_b)
    cax.text(0.5, 1.09, f"{df['carbons'].max():.0f}", transform=cax.transAxes, ha='center', va='bottom',
             fontsize=fontsize_b)
    cax.annotate('Carbons', xy=(0, 1.09), xycoords='axes fraction', xytext=(0, fontsize_b + 3),
                 textcoords='offset points', ha='left', va='bottom', fontsize=fontsize_b)
    above = mtransforms.ScaledTranslation(0, (2 * fontsize_b + 12) / 72, ax.figure.dpi_scale_trans)
    ax.legend(handles=dha_key(), loc='lower left', bbox_to_anchor=(0, 1.09), bbox_transform=cax.transAxes + above,
              frameon=False, borderpad=0, borderaxespad=0, handlelength=1, handletextpad=0.4, labelspacing=0.3)

    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_xlabel('Number of double bonds')
    ax.set_ylabel(r'$\Delta$CLR$_2$')
    ax.set_title(title)


def plot_ad_effect_by_double_bonds_per_class(log2, meta, fig):
    df = ad_effects(log2, meta)
    df = df[df['lipid_class'].isin(['PC', 'PE', 'PE O-', 'PS', 'SM'])]
    classes = sorted(df['lipid_class'].unique(), key=LIPID_ORDER.__getitem__)
    axes = fig.subplots(1, len(classes) + 1, squeeze=False)[0]
    axes[0].get_subplotspec().get_gridspec().update(wspace=0.06)
    for ax in axes[1:len(classes)]:
        ax.sharey(axes[0])
        ax.tick_params(labelleft=False)
    hue_norm = (df['carbons'].min(), df['carbons'].max())

    for ax, cls in zip(axes, classes):
        sub = df[df['lipid_class'] == cls]
        for mask, alpha, lw in layers(sub):
            if mask.any():
                sns.scatterplot(data=sub[mask], x='double_bonds', y='beta', hue='carbons', palette='viridis_r',
                                hue_norm=hue_norm, s=MS_VOLCANO, linewidth=lw, edgecolor='red', alpha=alpha,
                                legend=False, ax=ax)
        ax.axhline(0, color='gray', lw=0.7, ls='--')
        fit_data = sub[['double_bonds', 'beta']].dropna()
        add_fit(ax, fit_data['double_bonds'], fit_data['beta'])
        ax.set_title(cls)
        ax.set(xlabel='Number of double bonds', ylabel='')
    axes[0].set_ylabel(r'AD vs. Ctrl $\Delta$CLR$_2$')

    ax_leg = axes[-1]
    ax_leg.axis('off')
    sns.scatterplot(data=df, x='double_bonds', y='beta', hue='carbons', palette='viridis_r', hue_norm=hue_norm,
                    s=MS_VOLCANO, linewidth=0, ax=ax_leg)
    ax_leg.collections[0].set_visible(False)
    sns.move_legend(ax_leg, 'center left', title='Carbons', title_fontsize=fontsize_a, frameon=False)
    ax_leg.add_artist(ax_leg.get_legend())
    ax_leg.legend(handles=dha_key(), loc='center right', frameon=False, handlelength=1, handletextpad=0.4)

    title = fig.suptitle('Brain', fontsize=fontsize_a)

    def place_title():
        renderer = fig.canvas.get_renderer()
        title.set_x(0.5 * (axes[0].get_position().x0 + axes[-2].get_position().x1))
        top = max(ax.get_tightbbox(renderer).y1 for ax in axes[:-1]) + 8 * fig.dpi / 72
        title.set_y(fig.transSubfigure.inverted().transform((0, top))[1])

    after_layout(axes[0], place_title)
    return axes[0]