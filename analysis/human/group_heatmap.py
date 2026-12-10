import numpy as np
import pandas as pd
import matplotlib.transforms as mtransforms
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
import seaborn as sns
from scipy.cluster import hierarchy
from style import CLASS_COLORS, fontsize_a, fontsize_b
from utils import extract_class

STRIP_COLORS = {'APOE': {'E33': '#9f457d', 'E34': '#70b8ca'},
                'Sex': {'F': '#058dff', 'M': '#a3d5ff'},
                'AD status': {'Ctrl': '#ffb7c5', 'AD': '#de3163'}}
SUBAXES = {'tree': (0, 0, 0.079964, 0.956022), 'groups': (0.080191, 0, 0.089959, 0.956022),
           'classes': (0.174476, 0.956544, 0.825524, 0.043456), 'heatmap': (0.174476, 0, 0.825524, 0.956022)}


def group_means(zscore, meta):
    means = {}
    for sex in ['M', 'F']:
        for diagnosis in ['Ctrl', 'AD']:
            for genotype in ['E33', 'E34']:
                mask = (meta['sex'] == sex) & (meta['diagnosis'] == diagnosis) & (meta['genotype'] == genotype)
                if mask.any():
                    means[(genotype, sex, diagnosis)] = zscore.loc[meta.index[mask]].mean(axis=0)
    return pd.DataFrame(means).T


def label_class_strip(ax, classes, fontsize):
    n = len(classes)
    blocks = []
    for i, cls in enumerate(classes):
        if blocks and blocks[-1][0] == cls:
            blocks[-1][2] = i
        else:
            blocks.append([cls, i, i])
    pos = ax.get_position()
    cols_per_pt = n / (pos.width * ax.figure.get_figwidth() * 72)
    gap, row_h, pad = 1, fontsize + 13, 3 * fontsize * cols_per_pt / 8
    narrow = []
    for cls, first, last in blocks:
        x = (first + last + 1) / 2
        w = len(cls) * 0.65 * fontsize * cols_per_pt
        if w <= last + 1 - first:
            ax.annotate(cls, xy=(x, 1), xycoords=ax.get_xaxis_transform(), xytext=(0, gap), textcoords='offset points',
                        ha='center', va='bottom', fontsize=fontsize, annotation_clip=False)
        else:
            narrow.append([cls, x, w, x - w / 2])
    for i in range(1, len(narrow)):
        narrow[i][3] = max(narrow[i][3], narrow[i - 1][3] + narrow[i - 1][2] + pad)
    narrow[-1][3] = min(narrow[-1][3], n - narrow[-1][2])
    for i in range(len(narrow) - 2, -1, -1):
        narrow[i][3] = min(narrow[i][3], narrow[i + 1][3] - pad - narrow[i][2])
    narrow[0][3] = max(narrow[0][3], 0)

    elbow_lo = gap + fontsize + 2
    elbow_hi = elbow_lo + 6
    text_y = gap + row_h
    line = dict(arrowstyle='-', lw=0.5, color='k', shrinkA=0, shrinkB=0)
    at_strip = ax.get_xaxis_transform()
    at_lo = mtransforms.offset_copy(at_strip, fig=ax.figure, y=elbow_lo, units='points')
    at_hi = mtransforms.offset_copy(at_strip, fig=ax.figure, y=elbow_hi, units='points')
    for cls, x, w, lo in narrow:
        x_txt = lo + w / 2
        dx = (x_txt - x) / cols_per_pt
        ax.annotate('', xy=(x, 1), xycoords=at_strip, xytext=(0, elbow_lo), textcoords='offset points',
                    annotation_clip=False, arrowprops=line)
        ax.annotate('', xy=(x, 1), xycoords=at_lo, xytext=(dx, elbow_hi - elbow_lo), textcoords='offset points',
                    annotation_clip=False, arrowprops=line)
        ax.annotate('', xy=(x_txt, 1), xycoords=at_hi, xytext=(0, text_y - 1 - elbow_hi), textcoords='offset points',
                    annotation_clip=False, arrowprops=line)
        ax.annotate(cls, xy=(x_txt, 1), xycoords=at_strip, xytext=(0, text_y), textcoords='offset points',
                    ha='center', va='bottom', fontsize=fontsize, annotation_clip=False)
    return text_y + fontsize + 4


def plot_group_heatmap(zscore, log2, meta, ax, title):
    means = group_means(zscore, meta)
    base_class = means.columns.to_series().map(lambda l: extract_class(l).replace(' O-', '').replace(' P-', '').strip())
    abundance = (2.0 ** log2).median(axis=0).reindex(means.columns)
    rank = {c: i for i, c in enumerate(abundance.groupby(base_class).sum().sort_values(ascending=False).index)}
    order = (pd.DataFrame({'rank': base_class.map(rank), 'abundance': abundance})
             .sort_values(['rank', 'abundance'], ascending=[True, False]).index)
    means = means[order]

    tree = hierarchy.dendrogram(hierarchy.linkage(means.values, method='median', metric='euclidean'),
                                no_plot=True, color_threshold=-np.inf)
    leaves = tree['leaves']

    fig = ax.figure
    p = ax.get_position()
    sub = {name: fig.add_axes([p.x0 + fx * p.width, p.y0 + fy * p.height, fw * p.width, fh * p.height])
           for name, (fx, fy, fw, fh) in SUBAXES.items()}

    sub['tree'].add_collection(LineCollection([list(zip(d, i)) for i, d in zip(tree['icoord'], tree['dcoord'])],
                                              linewidths=0.5, colors=(.2, .2, .2)))
    sub['tree'].set_ylim(0, len(leaves) * 10)
    sub['tree'].set_xlim(0, max(map(max, tree['dcoord'])) * 1.05)
    sub['tree'].invert_xaxis()
    sub['tree'].invert_yaxis()
    sub['tree'].axis('off')

    unique = {}
    codes = np.array([[unique.setdefault(STRIP_COLORS[strip][key[k]], len(unique)) for key in means.index]
                      for k, strip in enumerate(STRIP_COLORS)])
    sns.heatmap(codes[:, leaves].T, cmap=ListedColormap(list(unique)), cbar=False, ax=sub['groups'],
                xticklabels=False, yticklabels=False)
    for x in (1, 2):
        sub['groups'].axvline(x, color='white', linewidth=0.5)
    sub['groups'].set_xticks([-0.25, 0.9, 2.05], ['APOE', 'Sex', 'Dx'], rotation=45, ha='left', va='bottom')
    sub['groups'].xaxis.set_ticks_position('top')
    sub['groups'].tick_params(axis='x', labelsize=fontsize_b, length=0, pad=1)

    classes = base_class[order].tolist()
    class_colors = {c: i for i, c in enumerate(dict.fromkeys(CLASS_COLORS[c] for c in classes))}
    sns.heatmap(np.array([[class_colors[CLASS_COLORS[c]] for c in classes]]), cmap=ListedColormap(list(class_colors)),
                cbar=False, ax=sub['classes'], xticklabels=False, yticklabels=False)

    cax = fig.add_axes([p.x0 + 0.858607 * p.width, 0, 0.128074 * p.width, 0.031341 * p.height])
    sns.heatmap(means.iloc[leaves], cmap='vlag', vmin=-2, vmax=2, ax=sub['heatmap'], cbar_ax=cax,
                cbar_kws={'label': 'z-score', 'orientation': 'horizontal'}, xticklabels=False, yticklabels=False)
    sub['heatmap'].set_xlabel('')
    sub['heatmap'].set_ylabel('')
    cax.xaxis.set_ticks_position('top')
    cax.xaxis.set_label_position('top')
    cax.set_xlabel('z-score', fontsize=fontsize_b, labelpad=1)
    cax.tick_params(labelsize=fontsize_b, length=1.5, pad=1)
    for spine in cax.spines.values():
        spine.set_linewidth(0.5)

    label_pt = label_class_strip(sub['classes'], classes, fontsize_b)
    strip_top = sub['classes'].get_position().y1
    fig_h_pt = fig.get_figheight() * 72
    sub['heatmap'].set_title(title, fontsize=fontsize_a,
                             pad=(strip_top - sub['heatmap'].get_position().y1) * fig_h_pt + label_pt + 2)
    cb = cax.get_position()
    cax.set_position([cb.x0, strip_top + (label_pt + 2) / fig_h_pt, cb.width, cb.height])