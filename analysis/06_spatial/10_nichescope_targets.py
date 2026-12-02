# Analysis: 06_spatial
# Purpose: 10 nichescope targets
# Status: historical statistics; use corrected inference in spatial_statistics.py. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Prevent any cross-sample neighbours while retaining within-sample micrometre distances.
    # Add sample metadata to scores.
    # Air q90 high-score burden per sample; original paper uses upper quantiles to display niche cells.
    # Interpretability heatmaps.
    # Group effect forest.
    # Spatial maps for top 3 components by CCA correlation, plotted in original coordinates.
    # compact serializable meta
# Combine all statistical tables and control FDR across targets/components/metrics.

from pathlib import Path
from itertools import combinations, product
import os, sys, json, pickle, warnings, gc
warnings.filterwarnings('ignore')
os.environ['R_LIBS_USER'] = 'data/server/R/nichescope-library'
SRC = 'data/server/anaconda3/envs/NicheScope/lib/python3.9/site-packages/NicheScope-main/src'
sys.path.insert(0, SRC)
import numpy as np, pandas as pd, scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
from statsmodels.stats.multitest import multipletests
from niche_detection import nichescope_share, compute_N, compute_niche_score
ROOT = Path('data/server/BPD_HUAIAN/ST/ST_analysis')
OUT = ROOT / 'nichescope_targets'
TAB = OUT / 'tables'
FIG = OUT / 'figures'
OBJ = OUT / 'objects'
LOG = OUT / 'logs'
for p in [OUT, TAB, FIG, OBJ, LOG]:
    p.mkdir(parents=True, exist_ok=True)
TARGETS = ['Fibroblast', 'AT1', 'AT2']
SAMPLE_ORDER = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gxz12', 'gcz13', 'gcz14', 'gcz15']
np.random.seed(20261008)

def bh(p):
    return multipletests(p, method='fdr_bh')[1]

def exact_perm(tab, col):
    obs = tab.groupby('condition')[col].mean()
    effect = float(obs['Hyperoxia'] - obs['Air'])
    sels = list(combinations(range(6), 3))
    arr = []
    for sx in ['Male', 'Female']:
        arr.append(tab[tab.sex == sx].sort_values(['condition', 'sample_id'])[col].to_numpy())
    null = []
    for a, b in product(sels, sels):
        dif = []
        for v, sel in [(arr[0], a), (arr[1], b)]:
            m = np.zeros(6, bool)
            m[list(sel)] = True
            dif.append(v[m].mean() - v[~m].mean())
        null.append(np.mean(dif))
    null = np.asarray(null)
    return (effect, float(np.mean(np.abs(null) >= abs(effect) - 1e-12)), len(null))

def set_hvg_rank(ad):
    X = ad.X.tocsr()
    mean = np.asarray(X.mean(0)).ravel()
    mean2 = np.asarray(X.power(2).mean(0)).ravel()
    var = np.maximum(mean2 - mean * mean, 0)
    score = var / (mean + 0.05)
    rank = np.empty(ad.n_vars, int)
    rank[np.argsort(-score)] = np.arange(ad.n_vars)
    ad.var['highly_variable_rank'] = rank

def prep():
    a = sc.read_h5ad(ROOT / 'objects/ST_12samples_deconvolved_niches_stress.h5ad')
    a.obs['cell_id'] = a.obs_names.astype(str)
    a.obs['cell_type'] = pd.Categorical(a.obs.deconv_celltype.astype(str))
    a.obs['sub_cell_type'] = pd.Categorical(a.obs.deconv_celltype.astype(str))
    xy = np.asarray(a.obsm['spatial'], np.float64).copy()
    sm = a.obs.sample_id.astype(str).to_numpy()
    for i, sid in enumerate(SAMPLE_ORDER):
        xy[sm == sid, 0] += i * 100000.0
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
        set_hvg_rank(z)
    return (a, air, bpd)

def save_matrix_heatmap(df, title, path, cmap='viridis', figsize=None):
    if figsize is None:
        figsize = (max(7, df.shape[1] * 1.2), max(4, df.shape[0] * 0.38))
    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(df, cmap=cmap, ax=ax)
    ax.set_title(title)
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)

def run_target(target, air, bpd, full):
    print('START', target, flush=True)
    kwargs = dict(sigma=20, cutoff=0.05, n_hvg=1500, max_cand_genes=300, cov_thres=0.05, cov_test_null=False, use_cov_test_genes=True, cca_comp=6, px=0.6, pz=0.5, sort_comp_by_corr=True, cell_id_key='cell_id', cell_type_key='cell_type', sub_cell_type_key='sub_cell_type')
    meta = nichescope_share(air, bpd, target, **kwargs)
    fallback = False
    if meta is None:
        fallback = True
        kwargs.update(n_hvg=600, use_cov_test_genes=False, max_cand_genes=None)
        meta = nichescope_share(air, bpd, target, **kwargs)
    if meta is None:
        raise RuntimeError(f'NicheScope failed for {target}')
    comps = list(meta['udf'].columns)
    meta['udf'].to_csv(TAB / f'{target}_MCN_gene_coefficients.csv')
    meta['vdf'].to_csv(TAB / f'{target}_MCN_celltype_coefficients.csv')
    pd.DataFrame({'component': comps, 'CCA_correlation': meta['cors'], 'scaling_d': meta['ds']}).to_csv(TAB / f'{target}_MCN_correlations.csv', index=False)
    if meta.get('cov_target') is not None:
        meta['cov_target'].to_csv(TAB / f'{target}_candidate_gene_covariance_test.csv', index=False)
    pd.DataFrame({'gene': meta['cca_genes']}).to_csv(TAB / f'{target}_candidate_genes.csv', index=False)
    score = pd.concat([meta['score_df1'].assign(condition='Air'), meta['score_df2'].assign(condition='Hyperoxia')], ignore_index=True)
    obs = full.obs[['sample_id', 'sex', 'condition']].copy()
    obs['cell_id'] = full.obs_names.astype(str)
    score = score.merge(obs, on=['cell_id', 'condition'], how='left', validate='one_to_one')
    score.to_csv(TAB / f'{target}_cell_MCN_scores.csv.gz', index=False, compression='gzip')
    rows = []
    thresholds = {}
    for c in comps:
        scol = 'S_' + c
        th = float(score.loc[score.condition == 'Air', scol].quantile(0.9))
        thresholds[c] = th
        score['high_' + c] = score[scol] > th if th == 0 else score[scol] >= th
        for sid in SAMPLE_ORDER:
            z = score[score.sample_id.astype(str) == sid]
            rows.append({'target_cell': target, 'sample_id': sid, 'component': c, 'threshold_Air_q90': th, 'target_cells': len(z), 'mean_score': z[scol].mean(), 'median_score': z[scol].median(), 'high_fraction': z['high_' + c].mean()})
    burden = pd.DataFrame(rows).merge(full.obs[['sample_id', 'condition', 'sex']].drop_duplicates().astype({'sample_id': str}), on='sample_id')
    burden.to_csv(TAB / f'{target}_MCN_burden_by_sample.csv', index=False)
    stats = []
    for c in comps:
        z = burden[burden.component == c]
        for metric in ['mean_score', 'high_fraction']:
            effect, p, n = exact_perm(z, metric)
            m = z.groupby('condition')[metric].mean()
            stats.append({'target_cell': target, 'component': c, 'metric': metric, 'Air_mean': m['Air'], 'Hyperoxia_mean': m['Hyperoxia'], 'Hyperoxia_minus_Air': effect, 'permutation_p_two_sided': p, 'permutations': n})
    stats = pd.DataFrame(stats)
    stats['BH_FDR_within_target'] = bh(stats.permutation_p_two_sided)
    stats.to_csv(TAB / f'{target}_MCN_Hyperoxia_vs_Air.csv', index=False)
    save_matrix_heatmap(meta['vdf'].T, f'{target}: MCN-associated neighbouring cell types', FIG / f'{target}_MCN_celltype_coefficients_heatmap.png', 'mako')
    topgenes = []
    for c in comps:
        for rank, (g, v) in enumerate(meta['udf'][c].sort_values(ascending=False).head(15).items(), 1):
            topgenes.append({'component': c, 'rank': rank, 'gene': g, 'coefficient': v})
    tg = pd.DataFrame(topgenes)
    tg.to_csv(TAB / f'{target}_MCN_top_genes.csv', index=False)
    genes = list(dict.fromkeys(tg.gene))
    gm = meta['udf'].loc[genes, comps]
    save_matrix_heatmap(gm, f'{target}: top MCN-associated genes', FIG / f'{target}_MCN_top_genes_heatmap.png', 'rocket_r', (9, max(7, len(genes) * 0.18)))
    pv = burden.pivot(index='sample_id', columns='component', values='high_fraction').reindex(SAMPLE_ORDER)
    save_matrix_heatmap(pv, f'{target}: high MCN-score fraction by sample', FIG / f'{target}_MCN_burden_by_sample_heatmap.png', 'YlOrRd')
    ef = stats[stats.metric == 'high_fraction'].set_index('component').loc[comps]
    fig, ax = plt.subplots(figsize=(8, 4.8))
    y = np.arange(len(ef))
    ax.axvline(0, c='k', lw=1)
    ax.scatter(ef.Hyperoxia_minus_Air, y, c=np.where(ef.Hyperoxia_minus_Air > 0, '#c44e52', '#4c72b0'), s=65)
    for yy, (x, q) in enumerate(zip(ef.Hyperoxia_minus_Air, ef.BH_FDR_within_target)):
        ax.text(x, yy + 0.18, f' FDR={q:.3f}', fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(ef.index)
    ax.set_xlabel('Hyperoxia minus Air: high-score fraction')
    ax.set_title(f'{target} MCN burden')
    fig.tight_layout()
    fig.savefig(FIG / f'{target}_MCN_Hyperoxia_vs_Air.png', dpi=300)
    plt.close(fig)
    top = comps[:min(3, len(comps))]
    orig = np.asarray(full.obsm['spatial'])
    sm = full.obs.sample_id.astype(str).to_numpy()
    for c in top:
        val = score.set_index('cell_id')['S_' + c]
        fig, axs = plt.subplots(3, 4, figsize=(16, 12), constrained_layout=True)
        vmax = float(score['S_' + c].quantile(0.99))
        vmax = max(vmax, 1e-06)
        for ax, sid in zip(axs.ravel(), SAMPLE_ORDER):
            bg = np.where(sm == sid)[0]
            ax.scatter(orig[bg, 0], -orig[bg, 1], s=0.08, c='#e8e8e8', rasterized=True)
            ids = full.obs_names[bg]
            keep = [x for x in ids if x in val.index]
            if keep:
                ix = full.obs_names.get_indexer(keep)
                vv = val.loc[keep].to_numpy()
                ax.scatter(orig[ix, 0], -orig[ix, 1], c=vv, s=0.22, cmap='magma', vmin=0, vmax=vmax, rasterized=True)
            md = full.obs.loc[ids[0]]
            ax.set_title(f'{sid} | {md.condition} {md.sex}')
            ax.axis('off')
            ax.set_aspect('equal')
        fig.suptitle(f'{target} | {c} NicheScope score')
        fig.savefig(FIG / f'{target}_{c}_spatial_12samples.png', dpi=250, bbox_inches='tight')
        plt.close(fig)
    with open(OBJ / f'{target}_nichescope_meta.pkl', 'wb') as f:
        pickle.dump({k: v for k, v in meta.items() if k not in ['N_target_df1', 'N_target_df2', 'score_df1', 'score_df2']}, f)
    json.dump({'target': target, 'fallback_without_covariance_selection': fallback, 'params': kwargs, 'thresholds_Air_q90': thresholds, 'components': comps, 'CCA_correlations': [float(x) for x in meta['cors']]}, open(TAB / f'{target}_run_summary.json', 'w'), indent=2)
    print('DONE', target, 'components', comps, 'fallback', fallback, flush=True)
    del meta, score, burden
    gc.collect()
full, air, bpd = prep()
for t in TARGETS:
    run_target(t, air, bpd, full)
allstats = pd.concat([pd.read_csv(TAB / f'{t}_MCN_Hyperoxia_vs_Air.csv') for t in TARGETS], ignore_index=True)
allstats['BH_FDR_global'] = bh(allstats.permutation_p_two_sided)
allstats.to_csv(TAB / 'all_targets_MCN_Hyperoxia_vs_Air.csv', index=False)
print('ALL_DONE', flush=True)
