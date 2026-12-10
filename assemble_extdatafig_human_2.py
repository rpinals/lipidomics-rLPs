import sys
sys.path[:0] = ['analysis', 'analysis/human']

import matplotlib.pyplot as plt
from utils import load
from layout import place_axes, letters_above_axes, save
from tissue_overview import plot_sample_correlation, plot_tissue_pca
from group_heatmap import plot_group_heatmap


def main():
    tissues_log2, tissues_meta = load('human', 'tissues')

    margin_left, margin_xlabel, margin_kde = 0.26, 0.24, 0.28
    margin_heat_top, pad, gap_row = 0.65, 0.04, 0.22
    size = 1.281
    heat_w = (7.2 - 0.08 - margin_left - 0.18) / 2
    heat_h = heat_w * 0.436
    row0_h = max(margin_kde + size + margin_xlabel, margin_heat_top + heat_h)
    fig_h = pad + row0_h + gap_row + margin_heat_top + heat_h + pad
    fig = plt.figure(figsize=(7.2, fig_h))

    row0_y = fig_h - pad - margin_kde - size
    ax_a = place_axes(fig, margin_left, row0_y, size, size)
    plot_sample_correlation(tissues_log2, tissues_meta, ax_a, by_cohort=True)
    ax_b = place_axes(fig, margin_left + size + margin_left + 0.12, row0_y, size, size)
    plot_tissue_pca(tissues_log2, tissues_meta, ax_b, by_cohort=True, ylim_top=19)

    row1_y = fig_h - pad - row0_h - gap_row - margin_heat_top - heat_h
    right = margin_left + heat_w + 0.18
    heatmaps = {}
    for letter, name, title, x, y in (('c', 'brain', 'Brain', right, fig_h - pad - margin_heat_top - heat_h),
                                      ('d', 'csf', 'CSF', margin_left, row1_y),
                                      ('e', 'serum', 'Serum', right, row1_y)):
        zscore, meta = load('human', name, 'zscore')
        log2, _ = load('human', name)
        heatmaps[letter] = place_axes(fig, x, y, heat_w, heat_h)
        heatmaps[letter].axis('off')
        plot_group_heatmap(zscore, log2, meta, heatmaps[letter], title)

    letters_above_axes(fig, [[(ax_a, 'a'), (ax_b, 'b'), (heatmaps['c'], 'c')],
                             [(heatmaps['d'], 'd'), (heatmaps['e'], 'e')]])
    save(fig, 'figureExtData_human_2.svg')


if __name__ == '__main__':
    main()