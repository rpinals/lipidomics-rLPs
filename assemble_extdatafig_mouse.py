import sys
sys.path[:0] = ['analysis', 'analysis/mouse']

import matplotlib.pyplot as plt
from utils import load
from layout import finish_layout, letters_above_axes, save
from volcano import plot_volcano
from tissue_overview import plot_sample_correlation, plot_tissue_pca
from brain_pca import plot_brain_pca
from aging import plot_tg_aging_by_double_bonds, plot_ce_aging_by_double_bonds, plot_csf_vs_brain_aging
from tissue_correlation import plot_csf_correlation_heatmap, add_correlation_colorbar


def main():
    brain, brain_meta = load('mouse', 'brain')
    csf, csf_meta = load('mouse', 'csf')
    zscores = {name: load('mouse', name, 'zscore') for name in ('brain', 'csf', 'plasma')}
    tissues, tissues_meta = load('mouse', 'tissues')

    fig = plt.figure(figsize=(7.2, 6.68), layout='constrained')
    grid = fig.add_gridspec(3, 1, height_ratios=[1, 1.163, 1.28])

    row0 = grid[0].subgridspec(1, 5, wspace=0.06, width_ratios=[1.59, 0.12, 1.45, 1.11, 1.25])
    ax_a = fig.add_subplot(row0[0])
    plot_sample_correlation(tissues, tissues_meta, ax_a)
    ax_a.set_anchor('E')
    ax_b = fig.add_subplot(row0[2])
    plot_tissue_pca(tissues, tissues_meta, ax_b)
    ax_c = fig.add_subplot(row0[3])
    plot_brain_pca(*zscores['brain'], ax_c)
    ax_d = fig.add_subplot(row0[4])
    plot_tg_aging_by_double_bonds(brain, brain_meta, ax_d)

    row1 = grid[1].subgridspec(1, 3, wspace=0.3, width_ratios=[0.8, 1.45, 1.08])
    ax_e = fig.add_subplot(row1[0])
    plot_volcano(brain, brain_meta[brain_meta['age'] == 12], 'sex', 'f', 'm', ax_e, 'Aged Brain: Female vs. Male')
    ax_f = plot_ce_aging_by_double_bonds(csf, csf_meta, fig, row1[1])
    ax_g = fig.add_subplot(row1[2])
    plot_csf_vs_brain_aging(brain, csf, brain_meta, csf_meta, ax_g)
    ax_g.set_anchor('E')

    row2 = grid[2].subgridspec(2, 4, wspace=0, hspace=0, height_ratios=[1, 0.16])
    ax_h = [fig.add_subplot(row2[0, i]) for i in range(4)]
    ax_cbar = fig.add_subplot(row2[1, 0])
    for ax in ax_h + [ax_cbar]:
        ax.axis('off')

    letters_above_axes(fig, [[(ax_a, 'a'), (ax_b, 'b'), (ax_c, 'c'), (ax_d, 'd')],
                             [(ax_e, 'e'), (ax_f, 'f'), (ax_g, 'g')], [(ax_h[0], 'h')]], passes=2)
    fig.set_layout_engine('none')
    finish_layout(fig)
    for ax, (tissue, genotype) in zip(ax_h, [('brain', 'E3'), ('brain', 'E4'), ('plasma', 'E3'), ('plasma', 'E4')]):
        x_zscore, x_meta = zscores[tissue]
        mesh = plot_csf_correlation_heatmap(x_zscore, zscores['csf'][0], x_meta, zscores['csf'][1],
                                            tissue.capitalize(), genotype, ax)
    add_correlation_colorbar(mesh, ax_cbar.inset_axes([0.08, 0.55, 0.35, 0.15]))
    save(fig, 'figureExtData_mouse.svg', dpi=600)


if __name__ == '__main__':
    main()