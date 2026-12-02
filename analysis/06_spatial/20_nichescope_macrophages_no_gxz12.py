# Analysis: 06_spatial
# Purpose: 20 nichescope macrophages no gxz12
# Status: historical statistics; use corrected inference in spatial_statistics.py. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from pathlib import Path
from itertools import combinations, product
import os, sys, json, pickle, warnings, gc
warnings.filterwarnings('ignore')
os.environ['R_LIBS_USER'] = 'data/server/R/nichescope-library'
sys.path.insert(0, 'data/server/anaconda3/envs/NicheScope/lib/python3.9/site-packages/NicheScope-main/src')
import numpy as np, pandas as pd, scanpy as sc
from statsmodels.stats.multitest import multipletests
from niche_detection import nichescope_share
ROOT = Path('data/server/BPD_HUAIAN/ST/ST_analysis')
OUT = ROOT / 'outlier_removed_analysis/nichescope_macrophages'
TAB = OUT / 'tables'
OBJ = OUT / 'objects'
for p in [OUT, TAB, OBJ]:
    p.mkdir(parents=True, exist_ok=True)
TARGETS = ['Alveolar Macrophages', 'Mono/Macro']
SAMPLES = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gcz13', 'gcz14', 'gcz15']
np.random.seed(20261011)

def bh(x):
    return multipletests(np.asarray(x, float), method='fdr_bh')[1]

def exact_perm(tab, col):
    obs = tab.groupby('condition')[col].mean()
    effect = float(obs['Hyperoxia'] - obs['Air'])
    null = []
    blocks = []
    for sx in ['Male', 'Female']:
        z = tab[tab.sex == sx].sort_values('sample_id')
        v = z[col].to_numpy(float)
        nb = int((z.condition == 'Hyperoxia').sum())
        blocks.append((v, list(combinations(range(len(v)), nb))))
    for picks in product(*[x[1] for x in blocks]):
        ds = []
        for (v, _), sel in zip(blocks, picks):
            m = np.zeros(len(v), bool)
            m[list(sel)] = True
            ds.append(v[m].mean() - v[~m].mean())
        null.append(np.mean(ds))
    null = np.asarray(null)
    return (effect, float(np.mean(np.abs(null) >= abs(effect) - 1e-12)), len(null))

def hvg_rank(ad):
    X = ad.X.tocsr()
    mu = np.asarray(X.mean(0)).ravel()
    var = np.maximum(np.asarray(X.power(2).mean(0)).ravel() - mu * mu, 0)
    score = var / (mu + 0.05)
    rank = np.empty(ad.n_vars, int)
    rank[np.argsort(-score)] = np.arange(ad.n_vars)
    ad.var['highly_variable_rank'] = rank

def prep():
    a = sc.read_h5ad(ROOT / 'objects/ST_12samples_deconvolved_niches_stress.h5ad')
    a = a[a.obs.sample_id.astype(str) != 'gxz12'].copy()
    a.obs['cell_id'] = a.obs_names.astype(str)
    a.obs['cell_type'] = pd.Categorical(a.obs.deconv_celltype.astype(str))
    a.obs['sub_cell_type'] = pd.Categorical(a.obs.deconv_celltype.astype(str))
    xy = np.asarray(a.obsm['spatial'], float).copy()
    sm = a.obs.sample_id.astype(str).to_numpy()
    for i, s in enumerate(SAMPLES):
        xy[sm == s, 0] += i * 100000
    a.obs['x'] = xy[:, 0]
    a.obs['y'] = xy[:, 1]
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=10000.0)
    sc.pp.log1p(a)
    air = a[a.obs.condition.astype(str) == 'Air'].copy()
    bpd = a[a.obs.condition.astype(str) == 'Hyperoxia'].copy()
    for z in [air, bpd]:
        z.obs['cell_type'] = z.obs.cell_type.cat.remove_unused_categories()
        z.obs['sub_cell_type'] = z.obs.sub_cell_type.cat.remove_unused_categories()
        hvg_rank(z)
    return (a, air, bpd)

def run(target, air, bpd, full):
    safe = target.replace(' ', '_').replace('/', '_')
    print('START', target, flush=True)
    kw = dict(sigma=20, cutoff=0.05, n_hvg=1500, max_cand_genes=300, cov_thres=0.05, cov_test_null=False, use_cov_test_genes=True, cca_comp=6, px=0.6, pz=0.5, sort_comp_by_corr=True, cell_id_key='cell_id', cell_type_key='cell_type', sub_cell_type_key='sub_cell_type')
    meta = nichescope_share(air, bpd, target, **kw)
    fallback = False
    if meta is None:
        fallback = True
        kw.update(n_hvg=600, use_cov_test_genes=False, max_cand_genes=None)
        meta = nichescope_share(air, bpd, target, **kw)
    if meta is None:
        raise RuntimeError('NicheScope failed ' + target)
    comps = list(meta['udf'].columns)
    meta['udf'].to_csv(TAB / f'{safe}_MCN_gene_coefficients.csv')
    meta['vdf'].to_csv(TAB / f'{safe}_MCN_celltype_coefficients.csv')
    pd.DataFrame({'component': comps, 'CCA_correlation': meta['cors'], 'scaling_d': meta['ds']}).to_csv(TAB / f'{safe}_MCN_correlations.csv', index=False)
    if meta.get('cov_target') is not None:
        meta['cov_target'].to_csv(TAB / f'{safe}_candidate_gene_covariance_test.csv', index=False)
    pd.DataFrame({'gene': meta['cca_genes']}).to_csv(TAB / f'{safe}_candidate_genes.csv', index=False)
    score = pd.concat([meta['score_df1'].assign(condition='Air'), meta['score_df2'].assign(condition='Hyperoxia')], ignore_index=True)
    ob = full.obs[['sample_id', 'sex', 'condition']].copy()
    ob['cell_id'] = full.obs_names.astype(str)
    score = score.merge(ob, on=['cell_id', 'condition'], how='left', validate='one_to_one')
    score.to_csv(TAB / f'{safe}_cell_MCN_scores.csv.gz', index=False, compression='gzip')
    rows = []
    thresholds = {}
    for c in comps:
        scn = 'S_' + c
        th = float(score.loc[score.condition == 'Air', scn].quantile(0.9))
        thresholds[c] = th
        score['high_' + c] = score[scn] >= th
        for sid in SAMPLES:
            z = score[score.sample_id.astype(str) == sid]
            rows.append({'target_cell': target, 'sample_id': sid, 'component': c, 'threshold_Air_q90': th, 'target_cells': len(z), 'mean_score': z[scn].mean(), 'median_score': z[scn].median(), 'high_fraction': z['high_' + c].mean()})
    burden = pd.DataFrame(rows).merge(full.obs[['sample_id', 'condition', 'sex']].drop_duplicates().astype({'sample_id': str}), on='sample_id')
    burden.to_csv(TAB / f'{safe}_MCN_burden_by_sample.csv', index=False)
    st = []
    for c in comps:
        z = burden[burden.component == c]
        for metric in ['mean_score', 'high_fraction']:
            e, p, n = exact_perm(z, metric)
            m = z.groupby('condition')[metric].mean()
            st.append({'target_cell': target, 'component': c, 'metric': metric, 'Air_mean': m['Air'], 'Hyperoxia_mean': m['Hyperoxia'], 'Hyperoxia_minus_Air': e, 'permutation_p_two_sided': p, 'permutations': n})
    st = pd.DataFrame(st)
    st['BH_FDR_within_target'] = bh(st.permutation_p_two_sided)
    st.to_csv(TAB / f'{safe}_MCN_Hyperoxia_vs_Air.csv', index=False)
    tops = []
    for c in comps:
        for rank, (g, v) in enumerate(meta['udf'][c].sort_values(ascending=False).head(20).items(), 1):
            tops.append({'component': c, 'rank': rank, 'gene': g, 'coefficient': v})
    pd.DataFrame(tops).to_csv(TAB / f'{safe}_MCN_top_genes.csv', index=False)
    with open(OBJ / f'{safe}_nichescope_meta.pkl', 'wb') as f:
        pickle.dump({k: v for k, v in meta.items() if k not in ['N_target_df1', 'N_target_df2', 'score_df1', 'score_df2']}, f)
    json.dump({'target': target, 'excluded_sample': 'gxz12', 'fallback': fallback, 'params': kw, 'thresholds_Air_q90': thresholds, 'components': comps, 'CCA_correlations': [float(x) for x in meta['cors']]}, open(TAB / f'{safe}_run_summary.json', 'w'), indent=2)
    print('DONE', target, meta['cors'], flush=True)
    del meta, score, burden
    gc.collect()
full, air, bpd = prep()
for t in TARGETS:
    run(t, air, bpd, full)
allstats = pd.concat([pd.read_csv(TAB / f"{t.replace(' ', '_').replace('/', '_')}_MCN_Hyperoxia_vs_Air.csv") for t in TARGETS], ignore_index=True)
allstats['BH_FDR_global'] = bh(allstats.permutation_p_two_sided)
allstats.to_csv(TAB / 'macrophage_targets_MCN_Hyperoxia_vs_Air.csv', index=False)
print('ALL_DONE', flush=True)
