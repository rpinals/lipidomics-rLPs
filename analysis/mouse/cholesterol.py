import numpy as np
from matplotlib.lines import Line2D
from scipy import stats
from style import GENO_COLORS, MS_SAMPLE, fontsize_a, fontsize_b
from utils import format_p


def matched_animals(brain_meta, csf_meta, genotype):
    def keyed(meta):
        meta = meta[meta['genotype'] == genotype]
        key = meta['age'].astype(str) + '_' + meta['sex'] + '_' + meta['replicate'].astype(str)
        return meta.assign(key=key).reset_index()
    return keyed(brain_meta).merge(keyed(csf_meta), on='key', suffixes=('_br', '_csf'))


def plot_cholesterol_csf_vs_brain(brain_zscore, csf_zscore, brain_meta, csf_meta, axes, genotypes):
    brain, csf = brain_zscore['Cholesterol'], csf_zscore['Cholesterol']
    for i, (ax, genotype) in enumerate(zip(axes, genotypes)):
        color = GENO_COLORS[genotype]
        matched = matched_animals(brain_meta, csf_meta, genotype)
        for age, face in ((3, 'none'), (12, color)):
            sub = matched[matched['age_br'] == age]
            ax.scatter(brain[sub['sample_id_br']].values, csf[sub['sample_id_csf']].values, facecolors=face,
                       edgecolors=color, s=MS_SAMPLE, lw=0.7, marker='o')
        x, y = brain[matched['sample_id_br']].values, csf[matched['sample_id_csf']].values
        fit = stats.linregress(x, y)
        xs = np.linspace(x.min(), x.max(), 100)
        ax.plot(xs, fit.slope * xs + fit.intercept, color=color, lw=1.0)
        ax.text(0.96, 0.04, f'slope = {fit.slope:.2f}\nr = {fit.rvalue:.2f}\np = {format_p(fit.pvalue)}',
                transform=ax.transAxes, ha='right', va='bottom', fontsize=fontsize_b)
        ax.set_title(f'\\textit{{APOE{genotype[-1]}}}', fontsize=fontsize_a, usetex=True)
        if i == 0:
            ax.set_ylabel('Cholesterol Z-score (CSF)', fontsize=fontsize_a)
        else:
            ax.tick_params(labelleft=False)
        ax.set_xlabel('Cholesterol Z-score (Brain)', fontsize=fontsize_a)
        ax.tick_params(labelsize=fontsize_b)
    key = [Line2D([], [], marker='o', ls='none', markersize=3, markeredgewidth=0.7, markerfacecolor=face,
                  markeredgecolor='0.4', label=label) for face, label in (('none', '3 mo'), ('0.4', '12 mo'))]
    axes[0].legend(handles=key, loc='upper left', fontsize=fontsize_b, frameon=False, labelspacing=0.3,
                   handletextpad=0.3, borderpad=0.3)
    xlims, ylims = [ax.get_xlim() for ax in axes], [ax.get_ylim() for ax in axes]
    for ax in axes:
        ax.set_xlim(min(l[0] for l in xlims), max(l[1] for l in xlims))
        ax.set_ylim(min(l[0] for l in ylims), max(l[1] for l in ylims))