import sys
sys.path[:0] = ['analysis', 'analysis/human']

import pandas as pd
import matplotlib.pyplot as plt
from layout import place_axes, letters_above_axes, save
from donors import plot_donor_measure, add_donor_group_legend
from bridges import plot_bridge_scatter, plot_bridge_discrepancy

ROW0 = [('a', 'age_death', 'Age at Death (yr)', ('diagnosis', 'genotype'), 5),
        ('b', 'pmi', 'Postmortem Interval (h)', ('diagnosis', 'genotype'), 2),
        ('c', 'niareagansc', 'NIA-Reagan Score', ('genotype',), None),
        ('d', 'cogn_global_lv', 'Global Cognitive Function', ('genotype',), None),
        ('e', 'cogdx', 'Cognitive Diagnosis', ('genotype',), 1)]
ROW1 = [('f', 'ceradsc', 'CERAD Score', ('genotype',), 1),
        ('g', 'braaksc', 'Braak Score', ('genotype',), 1)]


def main():
    donors = pd.read_csv('data/processed/human/donors.csv', index_col=0)
    bridges = pd.read_csv('data/processed/human/bridges.csv')

    margin_left, margin_xticks, margin_xlabel = 0.26, 0.13, 0.24
    margin_stats, margin_title, legend_h = 0.18, 0.15, 0.12
    pad, gap_row, gap_legend, right = 0.04, 0.22, 0.05, 7.2 - 0.08
    w = (right - margin_left - 4 * 0.3675) / 5
    h = 0.956
    pitch = w + 0.3675
    margin_top = margin_stats + gap_legend + legend_h
    fig_h = pad + margin_top + h + margin_xticks + gap_row + margin_title + w + margin_xlabel + pad
    fig = plt.figure(figsize=(7.2, fig_h))

    row0_top = fig_h - pad - margin_top
    row1_top = row0_top - h - margin_xticks - gap_row - margin_title
    xs = [margin_left + i * pitch for i in range(5)]

    axes = {}
    for x, (letter, column, ylabel, tests, spacing) in zip(xs, ROW0):
        axes[letter] = place_axes(fig, x, row0_top - h, w, h)
        plot_donor_measure(donors, column, ylabel, axes[letter], tests, spacing)
    add_donor_group_legend(axes['e'], (margin_left + right) / 2 / 7.2, (row0_top + margin_stats + gap_legend) / fig_h)
    for x, (letter, column, ylabel, tests, spacing) in zip(xs, ROW1):
        axes[letter] = place_axes(fig, x, row1_top - h, w, h)
        plot_donor_measure(donors, column, ylabel, axes[letter], tests, spacing)
    for x, letter, fluid in ((xs[2], 'h', 'brain'), (xs[3], 'i', 'csf')):
        axes[letter] = place_axes(fig, x, row1_top - w, w, w)
        plot_bridge_scatter(bridges, fluid, axes[letter])
    axes['j'] = place_axes(fig, xs[4], row1_top - h, w, h)
    plot_bridge_discrepancy(bridges, axes['j'])

    letters_above_axes(fig, [[(axes[k], k) for k in 'abcde'], [(axes[k], k) for k in 'fghij']])
    save(fig, 'figureExtData_human_1.svg')


if __name__ == '__main__':
    main()