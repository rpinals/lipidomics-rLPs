import numpy as np
import pandas as pd
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
import matplotlib.transforms as mtransforms
from style import CLASS_COLORS, LABEL_FORMATTING, LIPID_ORDER, fontsize_a, fontsize_b
from utils import extract_class

LABEL_PT, STRIP_PT, TITLE_PT, XLABEL_PT = 10, 8, 12, 10


def matched_samples(x_meta, y_meta):
    def keyed(meta):
        key = meta['genotype'] + '_' + meta['age'].astype(str) + '_' + meta['sex'] + '_' + meta['replicate'].astype(str)
        return meta.assign(key=key).reset_index()
    return keyed(x_meta).merge(keyed(y_meta), on='key', suffixes=('_x', '_y'))


def gapped_order(columns):
    classes = np.array([extract_class(c) for c in columns])
    idx = np.argsort([LIPID_ORDER[c] for c in classes], kind='stable')
    classes = classes[idx]
    bases = [c.replace(' O-', '').replace(' P-', '').strip() for c in classes]
    take, widths, blocks, pos = [], [], [], 0
    starts = [i for i in range(len(bases)) if i == 0 or bases[i] != bases[i - 1]] + [len(bases)]
    for b, (start, end) in enumerate(zip(starts[:-1], starts[1:])):
        if b:
            take.append(-1)
            widths.append(2)
            pos += 2
        take += list(idx[start:end])
        widths += [1] * (end - start)
        blocks.append((bases[start], pos, pos + end - start, CLASS_COLORS[classes[start]]))
        pos += end - start
    return np.array(take), np.concatenate([[0], np.cumsum(widths)]), blocks


def plot_csf_correlation_heatmap(x_zscore, csf_zscore, x_meta, csf_meta, x_name, genotype, ax):
    fig = ax.get_figure()
    ax.axis('off')
    matched = matched_samples(x_meta[x_meta['genotype'] == genotype], csf_meta[csf_meta['genotype'] == genotype])
    x = x_zscore.reindex(matched['sample_id_x'].values)
    y = csf_zscore.reindex(matched['sample_id_y'].values)
    r = pd.DataFrame(np.hstack([y.values, x.values])).corr().iloc[:y.shape[1], y.shape[1]:].values
    x_take, x_edges, x_blocks = gapped_order(x.columns)
    y_take, y_edges, y_blocks = gapped_order(y.columns)
    r = np.ma.masked_where((y_take[:, None] < 0) | (x_take[None, :] < 0), r[np.ix_(y_take, x_take)])

    pos = ax.get_position()
    w_pt, h_pt = pos.width * fig.get_figwidth() * 72, pos.height * fig.get_figheight() * 72
    side = min(w_pt - LABEL_PT - STRIP_PT, h_pt - STRIP_PT - TITLE_PT - XLABEL_PT)
    x0, y0, w, h = (LABEL_PT + STRIP_PT) / w_pt, XLABEL_PT / h_pt, side / w_pt, side / h_pt
    ax_heat = ax.inset_axes([x0, y0, w, h])
    ax_top = ax.inset_axes([x0, y0 + h, w, STRIP_PT / h_pt])
    ax_left = ax.inset_axes([LABEL_PT / w_pt, y0, STRIP_PT / w_pt, h])
    mesh = ax_heat.pcolormesh(x_edges, y_edges, r, cmap='vlag', vmin=-1, vmax=1, rasterized=True)
    ax_heat.set_xlim(x_edges[0], x_edges[-1])
    ax_heat.set_ylim(y_edges[-1], y_edges[0])
    ax_heat.set_xticks([])
    ax_heat.set_yticks([])
    for spine in ax_heat.spines.values():
        spine.set_visible(False)
    ax_heat.set_xlabel(f'{x_name} lipids', fontsize=fontsize_a)
    ax_top.set_xlim(ax_heat.get_xlim())
    ax_top.set_ylim(0, 1)
    ax_left.set_ylim(ax_heat.get_ylim())
    ax_left.set_xlim(0, 1)

    renderer = fig.canvas.get_renderer()
    for strip, blocks, vertical in ((ax_top, x_blocks, False), (ax_left, y_blocks, True)):
        strip.axis('off')
        for base, lo, hi, color in blocks:
            if vertical:
                strip.add_patch(mpatches.Rectangle((0, lo), 1, hi - lo, facecolor=color, edgecolor='none'))
                xy, ends = (0.5, (lo + hi) / 2), [(0, lo), (0, hi)]
            else:
                strip.add_patch(mpatches.Rectangle((lo, 0), hi - lo, 1, facecolor=color, edgecolor='none'))
                xy, ends = ((lo + hi) / 2, 0.5), [(lo, 0), (hi, 0)]
            r_, g, b = mcolors.to_rgb(color)
            text = strip.text(*xy, base, ha='center', va='center', fontsize=fontsize_b * 0.7,
                              rotation=90 if vertical else 0,
                              color='white' if 0.299 * r_ + 0.587 * g + 0.114 * b < 0.5 else 'black')
            extent = text.get_window_extent(renderer)
            span = abs(np.diff(strip.transData.transform(ends)[:, 1 if vertical else 0])[0])
            if (extent.height if vertical else extent.width) > span:
                text.remove()
    ax_left.text(0, 0.5, 'CSF lipids', rotation=90, ha='right', va='center', fontsize=fontsize_a,
                 transform=mtransforms.offset_copy(ax_left.transAxes, fig=fig, x=-2, units='points'))
    ax_top.set_title(LABEL_FORMATTING[genotype], fontsize=fontsize_a, usetex=True)
    return mesh


def add_correlation_colorbar(mesh, cax):
    cb = cax.get_figure().colorbar(mesh, cax=cax, orientation='horizontal', ticks=[-1, 0, 1])
    cb.ax.tick_params(labelsize=fontsize_b)
    cax.text(1.05, 0.5, 'Pearson r', transform=cax.transAxes, ha='left', va='center', fontsize=fontsize_a)