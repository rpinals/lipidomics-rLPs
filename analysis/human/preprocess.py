import os
import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), '..', '..')
RAW = os.path.join(ROOT, 'data', 'raw', 'human')
OUT = os.path.join(ROOT, 'data', 'processed', 'human')

COHORTS = {'cohort1': 'Cohort1', 'cohort2': 'Cohort2'}
FLUIDS = {'brain': ('PFC-', 'Brain', 'brain'),
          'csf': ('CSF-', 'CSF', 'csf'),
          'serum': ('SER-', 'SER', 'plasma')}
DROP_SAMPLES = {'cohort1': {'brain': [], 'csf': ['CSF-34'], 'serum': []},
                'cohort2': {'brain': ['PFC-19', 'PFC-17', 'PFC-5', 'PFC-8'], 'csf': []}}
BRIDGES = {'brain': [('PFC-37', 'PFC-29')],
           'csf': [('CSF-37', 'CSF-37'), ('CSF-39', 'CSF-39')]}
LIPID_RENAMES = {'Chol': 'Cholesterol', 'DAG': 'DG', 'TAG': 'TG'}
TISSUE_LABELS = {'brain': 'Brain', 'csf': 'CSF', 'serum': 'Serum'}


def load_metadata(cohort, fluid):
    raw_dir = os.path.join(RAW, COHORTS[cohort])
    prefix, sample_type, _ = FLUIDS[fluid]
    key = pd.read_csv(os.path.join(raw_dir, 'projid_key.csv')).set_index('projid')
    dist = pd.read_excel(os.path.join(raw_dir, 'distribution_spreadsheet.xlsx'))
    dist.columns = [str(c).strip() for c in dist.columns]
    pos = dist[dist['Sample Type'].astype(str).str.strip() == sample_type][['Projid', 'Position']].set_index('Projid')
    meta = pd.merge(key, pos, left_index=True, right_index=True)
    meta['projid'] = meta.index
    meta['sample_id'] = prefix + meta['Position'].astype(int).astype(str)
    meta['diagnosis'] = np.where(meta['niareagansc'].isin([1, 2]), 'AD', 'Ctrl')
    meta['genotype'] = 'E' + meta['apoe_genotype'].astype(str)
    meta['sex'] = meta['msex'].map({0: 'F', 1: 'M'})
    return meta.set_index('sample_id')


def load_log2(cohort, fluid):
    raw_dir = os.path.join(RAW, COHORTS[cohort])
    raw = pd.read_excel(os.path.join(raw_dir, f'{FLUIDS[fluid][2]}_lipidomics.xlsx'))
    raw = raw.replace(LIPID_RENAMES, regex=True).set_index('feature').drop(columns='class')
    df = raw.T.drop(index=DROP_SAMPLES[cohort][fluid])
    df.index.name = 'sample_id'
    if fluid == 'brain':
        vol = pd.read_excel(os.path.join(raw_dir, 'sample_volume.xlsx')).set_index('shortname')
        vol = vol[next(c for c in vol.columns if 'analyzed' in str(c).lower())]
        shared = df.index.intersection(vol.index)
        df = df.loc[shared].divide(vol.loc[shared] * 5.0, axis=0)
    detected = df.astype(float).where(lambda x: x > 0)
    floor = (detected.min(axis=0) / 2).where(detected.notna().sum(axis=0) >= 4)
    return np.log2(detected.fillna(floor))


def zscore(df):
    return (df - df.mean()) / df.std()


def save(name, log2, meta):
    log2.to_csv(os.path.join(OUT, f'{name}_log2.csv'))
    zscore(log2).to_csv(os.path.join(OUT, f'{name}_zscore.csv'))
    meta.to_csv(os.path.join(OUT, f'{name}_meta.csv'))


def combine_cohorts(fluid):
    log2, metas = {}, {}
    for cohort in COHORTS:
        meta = load_metadata(cohort, fluid)
        l2 = load_log2(cohort, fluid)
        l2 = l2[l2.index.isin(meta.index)]
        meta = meta.loc[l2.index].copy()
        l2.index = cohort + '_' + l2.index
        meta.index = cohort + '_' + meta.index
        meta['cohort'] = cohort
        log2[cohort], metas[cohort] = l2, meta
    shared = log2['cohort1'].columns.intersection(log2['cohort2'].columns)
    combined = pd.concat([log2['cohort1'][shared], log2['cohort2'][shared]]).dropna(axis=1)
    return combined, pd.concat([metas['cohort1'], metas['cohort2']], join='inner')


def bridge_values(fluid, lipids):
    c1, c2 = load_log2('cohort1', fluid), load_log2('cohort2', fluid)
    return pd.concat([pd.DataFrame({'fluid': fluid, 'pair': n, 'lipid': lipids,
                                    'cohort1': c1.loc[id1, lipids].values,
                                    'cohort2': c2.loc[id2, lipids].values})
                      for n, (id1, id2) in enumerate(BRIDGES[fluid], 1)])


def add_donor_ids(metas):
    ids = {projid: f'hs_{i}' for i, projid in enumerate(pd.unique(pd.concat([m['projid'] for m in metas])), 1)}
    for meta in metas:
        meta.insert(0, 'donor_id', meta.pop('projid').map(ids))


def stack_tissues(tables):
    shared = tables['brain'][0].columns
    for log2, _ in tables.values():
        shared = shared.intersection(log2.columns)
    frames, metas = [], []
    for fluid, (log2, meta) in tables.items():
        meta = meta.loc[meta.index.intersection(log2.index)].copy()
        meta = meta.sort_values(['cohort', 'diagnosis', 'genotype', 'sex'])
        meta['tissue'] = TISSUE_LABELS[fluid]
        frames.append(log2.loc[meta.index, shared])
        metas.append(meta[['donor_id', 'tissue', 'cohort']])
    return pd.concat(frames), pd.concat(metas)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    tables = {}
    for fluid in ('brain', 'csf'):
        tables[fluid] = combine_cohorts(fluid)
    serum_meta = load_metadata('cohort1', 'serum')
    serum_meta['cohort'] = 'cohort1'
    serum = load_log2('cohort1', 'serum')
    tables['serum'] = serum[serum.index.isin(serum_meta.index)].dropna(axis=1), serum_meta
    add_donor_ids([meta for _, meta in tables.values()])
    for name, (log2, meta) in tables.items():
        save(name, log2, meta)

    log2, meta = stack_tissues(tables)
    log2.to_csv(os.path.join(OUT, 'tissues_log2.csv'))
    meta.to_csv(os.path.join(OUT, 'tissues_meta.csv'))
    donors = pd.concat([tables['brain'][1], tables['csf'][1]]).drop_duplicates('donor_id').set_index('donor_id')
    donors.to_csv(os.path.join(OUT, 'donors.csv'))
    pd.concat([bridge_values(fluid, tables[fluid][0].columns) for fluid in ('brain', 'csf')]).to_csv(
        os.path.join(OUT, 'bridges.csv'), index=False)