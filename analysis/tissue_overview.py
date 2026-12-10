import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import seaborn as sns
from sklearn.decomposition import PCA
from style import MS_VOLCANO, TISSUE_COLORS, fontsize_b

COHORT_COLORS = {'cohort1': 'black', 'cohort2': 'gray'}
COHORT_LABELS = {'cohort1': 'Cohort 1', 'cohort2': 'Cohort 2'}
COHORT_MARKERS = {'cohort1': 'o', 'cohort2': 's'}


def plot_sample_correlation(log2, meta, ax, by_cohort=False):
    corr = log2.T.corr()
    sns.heatmap(corr, mask=np.tril(np.ones(corr.shape, dtype=bool), k=-1), cmap='Greys', vmin=0, vmax=1, ax=ax,
                cbar=False, xticklabels=False, yticklabels=False, rasterized=True)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_box_aspect(1)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    tissues = list(dict.fromkeys(meta['tissue']))
    strips = [(meta['tissue'].map(tissues.index), [TISSUE_COLORS[t] for t in tissues])]
    if by_cohort:
        strips.append((meta['cohort'].map(list(COHORT_COLORS).index), list(COHORT_COLORS.values())))
    for i, (codes, colors) in enumerate(strips):
        codes = codes.to_numpy()
        kw = dict(aspect='auto', cmap=ListedColormap(colors), vmin=-0.5, vmax=len(colors) - 0.5,
                  interpolation='nearest')
        off = i * (0.03 + 0.008)
        for rect, image in (([0, 1.0 + off, 1, 0.03], codes[None, :]), ([1.0 + off, 0, 0.03, 1], codes[:, None])):
            strip = ax.inset_axes(rect)
            strip.imshow(image, **kw)
            strip.axis('off')

    cax = ax.inset_axes([0.16, 0.07, 0.035, 0.50] if by_cohort else [0.08, 0.05, 0.035, 0.40])
    cb = ax.figure.colorbar(ax.collections[0], cax=cax, ticks=[0, 0.5, 1])
    cb.ax.set_title('Correlation\nCoefficient', fontsize=fontsize_b, pad=3)
    cb.ax.tick_params(labelsize=fontsize_b, length=1.5, pad=1)
    cb.outline.set_visible(False)

    handles = [Patch(facecolor=TISSUE_COLORS[t], label=t) for t in tissues]
    if by_cohort:
        handles += [Patch(facecolor=c, label=COHORT_LABELS[k]) for k, c in COHORT_COLORS.items()]
    ax.legend(handles=handles, fontsize=fontsize_b, frameon=False, loc='lower left', bbox_to_anchor=(0.30, 0.0),
              handlelength=1.2, handleheight=1.2, labelspacing=0.4, borderpad=0.2)


def plot_tissue_pca(log2, meta, ax, by_cohort=False, ylim_top=None):
    z = (log2 - log2.mean()) / log2.std()
    pca = PCA(n_components=2, random_state=0)
    coords = pd.DataFrame(pca.fit_transform(z.values), index=z.index, columns=['PC1', 'PC2'])
    var = pca.explained_variance_ratio_ * 100
    tissues = list(dict.fromkeys(meta['tissue']))

    groups = meta.groupby(['tissue', 'cohort'] if by_cohort else ['tissue'], sort=False)
    for key, group in groups:
        tissue, cohort = key if by_cohort else (key[0], 'cohort1')
        sel = coords.loc[group.index]
        ax.scatter(sel['PC1'], sel['PC2'], s=MS_VOLCANO, alpha=0.5, lw=0, color=TISSUE_COLORS[tissue],
                   marker=COHORT_MARKERS[cohort], label=tissue if cohort == 'cohort1' else None)
    ax.set_box_aspect(1)
    ax.set_xlabel(f'PC1 ({var[0]:.0f}% Variance)')
    ax.set_ylabel(f'PC2 ({var[1]:.0f}% Variance)')
    if ylim_top is not None:
        ax.set_ylim(top=ylim_top)

    handles = ax.get_legend_handles_labels()[0]
    if by_cohort:
        handles += [Line2D([0], [0], marker=COHORT_MARKERS[c], color='gray', label=COHORT_LABELS[c], ls='none', ms=4)
                    for c in COHORT_MARKERS]
    legend = ax.legend(handles=handles, fontsize=fontsize_b, frameon=True, framealpha=1, edgecolor='gray',
                       loc='best', labelspacing=0.3, handletextpad=0.3, borderpad=0.3)
    legend.get_frame().set_linewidth(0.5)

    for rect, pc in (([0, 1, 1, 0.2], 'PC1'), ([1, 0, 0.2, 1], 'PC2')):
        kde = ax.inset_axes(rect)
        for tissue in tissues:
            values = coords.loc[meta.index[meta['tissue'] == tissue], pc]
            sns.kdeplot(ax=kde, color=TISSUE_COLORS[tissue], fill=True, alpha=0.2, linewidth=0.5,
                        **({'x': values} if pc == 'PC1' else {'y': values}))
        if pc == 'PC1':
            kde.set_xlim(ax.get_xlim())
        else:
            kde.set_ylim(ax.get_ylim())
        kde.axis('off')