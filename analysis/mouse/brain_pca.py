from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from style import GENO_COLORS, LABEL_FORMATTING, MS_SAMPLE, SEX_MARKERS, fontsize_b


def plot_brain_pca(zscore, meta, ax):
    pca = PCA(n_components=2)
    coords = pca.fit_transform(zscore.loc[meta.index].values)
    var = pca.explained_variance_ratio_ * 100
    for (x, y), (_, row) in zip(coords, meta.iterrows()):
        color = GENO_COLORS[row['genotype']]
        ax.scatter(x, y, marker=SEX_MARKERS[row['sex']], facecolors='white' if row['age'] == 3 else color,
                   edgecolors=color, s=MS_SAMPLE, lw=0.8, alpha=0.85)
    ax.set_xlabel(f'PC1 ({var[0]:.0f}% Variance)')
    ax.set_ylabel(f'PC2 ({var[1]:.0f}% Variance)')
    ax.set_title('Brain')
    handles = [Line2D([0], [0], marker='o', color='gray', label='3 mo', markerfacecolor='white', ms=4),
               Line2D([0], [0], marker='o', color='gray', label='12 mo', ms=4)]
    handles += [Line2D([0], [0], marker='o', color='w', label=LABEL_FORMATTING[g], markerfacecolor=GENO_COLORS[g],
                       markersize=6) for g in sorted(GENO_COLORS)]
    handles += [Line2D([0], [0], marker=SEX_MARKERS[s], color='gray', label=label, ms=4)
                for s, label in (('f', 'Female'), ('m', 'Male'))]
    legend = ax.legend(handles=handles, fontsize=fontsize_b, frameon=False, ncol=1, loc='best',
                       bbox_to_anchor=(1.05, 1))
    for text in legend.get_texts():
        text.set_usetex(True)