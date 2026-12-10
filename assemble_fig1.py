import sys
sys.path[:0] = ['analysis', 'analysis/human']

import matplotlib.pyplot as plt
from utils import load
from layout import finish_layout, letters_by_ink, word_left, save
from volcano import plot_volcano_with_class_bars
from abundance import plot_class_distribution, plot_rank_abundance
from double_bonds import plot_ad_effect_by_double_bonds
from class_effects import plot_class_ad_vs_apoe_effects, plot_class_covariate_heatmap
from cognition import plot_cognition_associations


def main():
    brain, brain_meta = load('human', 'brain')
    csf, csf_meta = load('human', 'csf')
    serum, _ = load('human', 'serum')

    fig = plt.figure(figsize=(7.2, 7.2), layout='constrained')
    fig.get_layout_engine().set(h_pad=0.1)
    grid = fig.add_gridspec(4, 1)

    row0 = grid[0].subgridspec(1, 2, wspace=0.1)
    ax_a = fig.add_subplot(row0[0])
    ax_a.axis('off')
    ax_b = fig.add_subplot(row0[1])
    plot_class_distribution(brain, csf, serum, ax_b)

    rows12 = grid[1:3].subgridspec(2, 8, wspace=0, width_ratios=[0.35, 1, 0.3, 0.2, 1, 0.2, 1, 0.35])
    axes = [[fig.add_subplot(rows12[r, c]) for c in (1, 2, 4, 6)] for r in (0, 1)]
    for (volcano, bars, double_bonds, classes), (log2, meta, name, scale, use_clr) in zip(
            axes, ((brain, brain_meta, 'Brain', 'Composition', True), (csf, csf_meta, 'CSF', 'Abundance', False))):
        plot_volcano_with_class_bars(log2, meta, 'diagnosis', 'AD', 'Ctrl', volcano, bars,
                                     f'{name} {scale}: AD vs. Ctrl', control_for=['cohort'], use_clr=use_clr)
        plot_ad_effect_by_double_bonds(log2, meta, double_bonds, f'{name}: AD vs. Ctrl')
        plot_class_ad_vs_apoe_effects(log2, meta, classes, name, use_clr=use_clr)

    row3 = grid[3].subgridspec(1, 7, wspace=0, width_ratios=[2.8, 0.1, 2.0, 0.1, 0.7, 0.1, 1.2])
    ax_i = fig.add_subplot(row3[0].subgridspec(3, 1, hspace=0, height_ratios=[0.15, 0.3, 0.15])[1])
    ax_j = fig.add_subplot(row3[2].subgridspec(1, 1)[0])
    ax_k = fig.add_subplot(row3[4])
    ax_k.axis('off')
    ax_l = fig.add_subplot(row3[6])
    plot_class_covariate_heatmap(csf, csf_meta, ax_i)
    colorbar_title = plot_rank_abundance(csf, csf_meta, ax_j)
    plot_cognition_associations(csf, csf_meta, ax_l)

    finish_layout(fig)
    (cv, cb, cd, ce), (fv, fb, fd, fe) = axes
    letters_by_ink(fig, [[(ax_a, 'a'), (ax_b, 'b')],
                         [(cv, 'c'), (cb, None), (cd, 'd'), (ce, 'e')],
                         [(fv, 'f'), (fb, None), (fd, 'g'), (fe, 'h')],
                         [(ax_i, 'i'), (ax_j, 'j'), (ax_k, 'k'), (ax_l, 'l')]],
                   columns=[('a', 'i'), ('c', 'f'), ('d', 'g'), ('e', 'h')],
                   x={'k': word_left(fig, colorbar_title, 'Ctrl')})
    save(fig, 'figure1_human.svg')
    save(fig, 'figure1_human.png', dpi=200)


if __name__ == '__main__':
    main()