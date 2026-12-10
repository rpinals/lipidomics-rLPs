import os
import re
import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), '..', '..')
RAW = os.path.join(ROOT, 'data', 'raw', 'mouse')
OUT = os.path.join(ROOT, 'data', 'processed', 'mouse')

FILES = {'brain': '22_0426_TSA_Rebecca_ApoE_C8-pos_Brain_Results.xlsx',
         'csf': '22_0426_TSA_Rebecca_ApoE_C8-pos_CSF_Results.xlsx',
         'plasma': '22_0426_TSA_Rebecca_ApoE_C8-pos_Plasma_Results.xlsx'}
ALIGNED = '22_0426_TSA_Rebecca_ApoE_C8-pos_Plasma-Brain-csf_Aligned.xlsx'
SAMPLE_RE = re.compile(r'^E(\d)_(\d+)_([mf])_(\d+)_(\w+)$', re.IGNORECASE)
TISSUE_OF_SUFFIX = {'br': 'Brain', 'csf': 'CSF', 'pl': 'Plasma'}


def read_results(name):
    path = os.path.join(RAW, name)
    head = pd.read_excel(path, header=None, nrows=20)
    header = head.index[head.apply(lambda row: row.astype(str).str.endswith('Compound_ID').any(), axis=1)][0]
    return pd.read_excel(path, header=header)


def sample_metadata(samples):
    parts = [SAMPLE_RE.match(s).groups() for s in samples]
    return pd.DataFrame({'genotype': ['E' + p[0] for p in parts], 'age': [int(p[1]) for p in parts],
                         'sex': [p[2].lower() for p in parts], 'replicate': [int(p[3]) for p in parts]},
                        index=pd.Index(samples, name='sample_id'))


def samples_by_lipids(raw):
    raw = raw[~raw.index.str.contains('iSTD', na=False)]
    raw = raw[raw.index.notna()]
    df = raw[[c for c in raw.columns if SAMPLE_RE.match(str(c))]].T.astype(float)
    df.index.name = 'sample_id'
    return df


def floor_log2(df):
    detected = df.where(df > 0)
    floor = (detected.min(axis=0) / 2).where(detected.notna().sum(axis=0) >= 4)
    return np.log2(detected.fillna(floor))


def tissue_table():
    raw = read_results(ALIGNED)
    names = raw['Metabolite']
    df = samples_by_lipids(raw.set_index(names.where(names.notna(), raw['(Plasma)Compound_ID'])))
    tissue = pd.Series([TISSUE_OF_SUFFIX[s.rsplit('_', 1)[1]] for s in df.index], index=df.index)
    log2 = pd.concat([floor_log2(df[tissue == t]) for t in sorted(tissue.unique())]).loc[df.index].dropna(axis=1)
    meta = sample_metadata(log2.index)
    meta['tissue'] = tissue
    order = pd.concat([meta[meta['tissue'] == t].sort_values(['genotype', 'age', 'sex', 'replicate'])
                       for t in TISSUE_OF_SUFFIX.values()]).index
    return log2.loc[order], meta.loc[order]


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    for tissue, name in FILES.items():
        df = samples_by_lipids(read_results(name).set_index('Metabolite'))
        log2 = floor_log2(df)
        log2.to_csv(os.path.join(OUT, f'{tissue}_log2.csv'))
        ((log2 - log2.mean()) / log2.std()).to_csv(os.path.join(OUT, f'{tissue}_zscore.csv'))
        sample_metadata(df.index).to_csv(os.path.join(OUT, f'{tissue}_meta.csv'))
    log2, meta = tissue_table()
    log2.to_csv(os.path.join(OUT, 'tissues_log2.csv'))
    meta.to_csv(os.path.join(OUT, 'tissues_meta.csv'))