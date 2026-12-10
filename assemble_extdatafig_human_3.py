import sys
sys.path[:0] = ['analysis', 'analysis/human']

import matplotlib.pyplot as plt
from utils import load
from layout import finish_layout, letters_by_ink, save
from volcano import plot_volcano_with_class_bars
from double_bonds import plot_ad_effect_by_double_bonds_per_class
from abundance import plot_ce_composition

E34_VS_E33 = '\\textit{APOE3/4} vs. \\textit{APOE3/3}'
VOLCANOES = [
    ('b', 1, 0, 'brain', None, 'genotype', 'E34', 'E33', True, 5, 'Brain Composition\n' + E34_VS_E33, None),
    ('c', 1, 1, 'brain', None, 'sex', 'F', 'M', True, 5, 'Brain Composition\nFemale vs. Male', None),
    ('d', 1, 2, 'csf', None, 'diagnosis', 'AD', 'Ctrl', True, 2, 'CSF Composition\nAD vs. Ctrl', None),
    ('e', 2, 0, 'csf', None, 'genotype', 'E34', 'E33', False, 5, 'CSF Abundance\n' + E34_VS_E33, None),
    ('f', 2, 1, 'csf', None, 'sex', 'F', 'M', False, 5, 'CSF Abundance\nFemale vs. Male', 1.1),
    ('g', 2, 2, 'csf', 'F', 'diagnosis', 'AD', 'Ctrl', False, 4, 'CSF Abundance\nFemale: AD vs. Ctrl', None),
    ('h', 2, 3, 'csf', 'M', 'diagnosis', 'AD', 'Ctrl', False, 4, 'CSF Abundance\nMale: AD vs. Ctrl', None),
    ('i', 3, 0, 'serum', None, 'diagnosis', 'AD', 'Ctrl', False, 5, 'Serum Abundance\nAD vs. Ctrl', None),
    ('j', 3, 1, 'serum', None, 'genotype', 'E34', 'E33', False, 5, 'Serum Abundance\n' + E34_VS_E33, None),
    ('k', 3, 2, 'serum', None, 'sex', 'F', 'M', False, 5, 'Serum Abundance\nFemale vs. Male', 1.1),
]


def main():
    data = {name: load('human', name) for name in ('brain', 'csf', 'serum')}

    fig = plt.figure(figsize=(7.2, 7.2), layout='constrained')
    fig.get_layout_engine().set(h_pad=0.1, w_pad=1 / 72)
    sf_carbon, sf_volcano = fig.subfigures(2, 1, height_ratios=[1.8, 5.4], hspace=0)
    axes = {'a': plot_ad_effect_by_double_bonds_per_class(*data['brain'], sf_carbon)}
    cell = {'a': (0, 0)}

    grid = sf_volcano.add_gridspec(3, 11, wspace=0, width_ratios=[1, 0.3, 0.1] * 3 + [1, 0.3])
    for letter, row, col, name, sex, group_col, group_a, group_b, use_clr, n_labels, title, xmax in VOLCANOES:
        log2, meta = data[name]
        if sex is not None:
            meta = meta[meta['sex'] == sex]
        axes[letter], cell[letter] = sf_volcano.add_subplot(grid[row - 1, 3 * col]), (row, col)
        plot_volcano_with_class_bars(log2, meta, group_col, group_a, group_b, axes[letter],
                                     sf_volcano.add_subplot(grid[row - 1, 3 * col + 1]), title, n_labels,
                                     control_for=None if name == 'serum' else ['cohort'], use_clr=use_clr,
                                     xmax=xmax, end_ticks=True)
    axes['l'], cell['l'] = sf_volcano.add_subplot(grid[2, 9:11]), (3, 3)
    (serum, serum_meta), (csf, csf_meta) = data['serum'], data['csf']
    plot_ce_composition(serum, csf, serum_meta, csf_meta, axes['l'])

    finish_layout(fig, freeze=True)
    letters_by_ink(fig, [[(axes[l], l) for l in axes if cell[l][0] == row] for row in range(4)],
                   columns=[[l for l in axes if cell[l][1] == col] for col in range(4)])
    save(fig, 'figureExtData_human_3.svg')


if __name__ == '__main__':
    main()