import sys
sys.path[:0] = ['analysis', 'analysis/human', 'analysis/mouse']

import matplotlib.pyplot as plt
from utils import load
from layout import finish_layout, letters_by_ink, save
from volcano import plot_volcano
from cross_species import plot_human_vs_mouse_brain
from aging import plot_csf_aging_volcanoes
from cholesterol import plot_cholesterol_csf_vs_brain


def main():
    human_brain, human_brain_meta = load('human', 'brain')
    brain, brain_meta = load('mouse', 'brain')
    brain_zscore, _ = load('mouse', 'brain', 'zscore')
    csf, csf_meta = load('mouse', 'csf')
    csf_zscore, _ = load('mouse', 'csf', 'zscore')

    fig = plt.figure(figsize=(7.2, 3.6), layout='constrained')
    fig.get_layout_engine().set(h_pad=0.1)
    grid = fig.add_gridspec(2, 1)

    row0 = grid[0].subgridspec(1, 4, wspace=0, width_ratios=[1, 0.15, 0.5, 0.5])
    ax_a = fig.add_subplot(row0[0])
    ax_a.axis('off')
    ax_b = [fig.add_subplot(row0[2])]
    ax_b.append(fig.add_subplot(row0[3], sharex=ax_b[0], sharey=ax_b[0]))
    plot_human_vs_mouse_brain(human_brain, human_brain_meta, brain, brain_meta, ax_b)

    row1 = grid[1].subgridspec(1, 7, wspace=0, width_ratios=[1.3, 0.1, 1.5, 1.5, 0.1, 1.5, 1.5])
    ax_c = fig.add_subplot(row1[0])
    plot_volcano(brain, brain_meta, 'age', 12, 3, ax_c, 'Brain: 12 mo vs. 3 mo', ylim=(-1.5, 37))
    ax_d = [fig.add_subplot(row1[2])]
    ax_d.append(fig.add_subplot(row1[3], sharex=ax_d[0], sharey=ax_d[0]))
    plot_csf_aging_volcanoes(csf, csf_meta, ax_d)
    ax_e = [fig.add_subplot(row1[c]) for c in (5, 6)]
    plot_cholesterol_csf_vs_brain(brain_zscore, csf_zscore, brain_meta, csf_meta, ax_e, ('E3', 'E4'))

    finish_layout(fig)
    letters_by_ink(fig, [[(ax_a, 'a'), (ax_b[0], 'b'), (ax_b[1], None)],
                         [(ax_c, 'c'), (ax_d[0], 'd'), (ax_d[1], None), (ax_e[0], 'e'), (ax_e[1], None)]],
                   columns=[('a', 'c')])
    save(fig, 'figure2_mouse.svg')
    save(fig, 'figure2_mouse.png', dpi=300)


if __name__ == '__main__':
    main()