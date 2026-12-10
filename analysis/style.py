import matplotlib as mpl
import seaborn as sns

sns.set_style('ticks', {'xtick.direction': 'in', 'ytick.direction': 'in'})

fontsize_a = 6
fontsize_b = 5
sns.set_context('paper', rc={
    'font.size': fontsize_a,
    'axes.titlesize': fontsize_a,
    'axes.labelsize': fontsize_a,
    'xtick.labelsize': fontsize_b,
    'ytick.labelsize': fontsize_b,
    'legend.fontsize': fontsize_b,
})

mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'mathtext.default': 'it',
    'mathtext.fontset': 'stixsans',
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.major.size': 2.0,
    'ytick.major.size': 2.0,
    'axes.labelpad': 1,
    'xtick.top': True,
    'ytick.right': True,
    'figure.dpi': 150,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
})

MS_VOLCANO = 7
MS_SAMPLE = 10
MS_SERIES = 4


def ms_pt(s):
    return s ** 0.5


PVAL_THRESH = 0.05

CLASS_COLORS = {
    'PC': '#c3e1dc', 'PC O-': '#c3e1dc', 'PC P-': '#c3e1dc',
    'PE': '#004b71', 'PE O-': '#004b71', 'PE P-': '#004b71',
    'PS': '#276c61', 'PI': '#b3d3e3', 'PA': '#4ba497', 'PG': '#4d97be', 'CL': '#9bcdc5',
    'LPC': '#006092', 'LPC O-': '#006092', 'LPC P-': '#006092',
    'LPE': '#80b5d1', 'LPE O-': '#80b5d1', 'LPS': '#87c2b9', 'LPI': '#1c4d46',
    'LPA': '#328b7d', 'LPG': '#73b8ae',
    'CE': '#ebb434', 'Cholesterol': '#c1733e', 'Chol': '#c1733e', 'Campesterol': '#f2cd76',
    '7-Dehydro-desmosterol': '#e5974d',
    'MG': '#5c3a4c', 'DG': '#c2a0b2', 'TG': '#9a607f',
    'Sphingosine': '#dcecc8', 'Cer': '#689F38', 'HexCer': '#AED581', 'SM': '#33691E', 'Sulf': '#8BC34A',
    'Palmitoyl-EA': '#BFD8E5', 'Linoleoyl-EA': '#6F8793',
    'Coenzyme': '#C83748', 'alpha-Tocopherol': '#F7A29F',
}

LIPID_ORDER = {
    'PC': 1, 'PC O-': 2, 'PC P-': 2.5, 'PE': 3, 'PE O-': 4, 'PE P-': 4.5, 'PS': 5, 'PI': 6, 'PA': 7,
    'PG': 8, 'CL': 9, 'LPC': 10, 'LPC O-': 11, 'LPC P-': 11.5, 'LPE': 12, 'LPE O-': 13, 'LPS': 14,
    'LPI': 15, 'LPA': 16, 'LPG': 17, 'CE': 18, 'Cholesterol': 19, 'Campesterol': 20,
    '7-Dehydro-desmosterol': 21, 'MG': 22, 'DG': 23, 'TG': 24, 'Sphingosine': 25, 'Cer': 26,
    'HexCer': 27, 'SM': 28, 'Sulf': 29, 'Palmitoyl-EA': 30, 'Linoleoyl-EA': 31, 'Coenzyme': 32,
    'alpha-Tocopherol': 33,
}

SEX_GENO_COLORS = {'F_E33': '#9d0c5f', 'M_E33': '#e195c0', 'F_E34': '#16a9c0', 'M_E34': '#9ee8f4'}
TISSUE_COLORS = {'CSF': '#9fdef2', 'Serum': '#d6a7bf', 'Plasma': '#d6a7bf', 'Brain': '#5EB0AD'}
GENO_COLORS = {'E3': '#9d0c5f', 'E2': '#e8b668', 'E4': '#16a9c0'}
LABEL_FORMATTING = {'E2': '\\textit{APOE2}', 'E3': '\\textit{APOE3}', 'E4': '\\textit{APOE4}'}
SEX_MARKERS = {'f': 'o', 'm': 's'}