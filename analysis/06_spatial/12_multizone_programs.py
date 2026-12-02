# Analysis: 06_spatial
# Purpose: 12 multizone programs
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from pathlib import Path
from itertools import combinations, product
import warnings, gc
warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
ROOT = Path('data/server/BPD_HUAIAN/ST/ST_analysis')
OUT = ROOT / 'multizone_programs'
TAB = OUT / 'tables'
FIG = OUT / 'figures'
OBJ = OUT / 'objects'
XEN = OUT / 'xenium_explorer'
for p in [OUT, TAB, FIG, OBJ, XEN]:
    p.mkdir(parents=True, exist_ok=True)
SAMPLE_ORDER = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gxz12', 'gcz13', 'gcz14', 'gcz15']
COLORS = {'Air': '#4C78A8', 'Hyperoxia': '#E45756'}
np.random.seed(20261008)

def bh(p):
    x = np.asarray(p, float)
    ok = np.isfinite(x)
    out = np.full(len(x), np.nan)
    if ok.any():
        out[ok] = multipletests(x[ok], method='fdr_bh')[1]
    return out

def exact_perm(tab, col):
    means = tab.groupby('condition')[col].mean()
    effect = float(means.get('Hyperoxia', np.nan) - means.get('Air', np.nan))
    sels = list(combinations(range(6), 3))
    null = []
    arrays = []
    for sx in ['Male', 'Female']:
        z = tab[tab.sex == sx].sort_values(['condition', 'sample_id'])
        arrays.append(z[col].to_numpy(float))
    if any((len(v) != 6 for v in arrays)):
        return (effect, np.nan, 0)
    for a, b in product(sels, sels):
        d = []
        for v, sel in [(arrays[0], a), (arrays[1], b)]:
            m = np.zeros(6, bool)
            m[list(sel)] = True
            d.append(v[m].mean() - v[~m].mean())
        null.append(np.mean(d))
    null = np.asarray(null)
    p = float(np.mean(np.abs(null) >= abs(effect) - 1e-12))
    return (effect, p, len(null))

def save_heat(df, title, path, cmap='vlag', center=0, annot=False, fmt='.2f', figsize=None):
    if figsize is None:
        figsize = (max(7, df.shape[1] * 0.65 + 3), max(4, df.shape[0] * 0.34 + 2))
    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(df, cmap=cmap, center=center, annot=annot, fmt=fmt, ax=ax, cbar_kws={'shrink': 0.7}, linewidths=0.15)
    ax.set_title(title)
    ax.set_xlabel('')
    ax.set_ylabel('')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
print('READ DATA', flush=True)
a = sc.read_h5ad(ROOT / 'objects/ST_12samples_deconvolved_niches_stress.h5ad')
a.obs_names_make_unique()
obs = a.obs
for c in ['sample_id', 'condition', 'sex', 'deconv_celltype', 'niche']:
    obs[c] = obs[c].astype(str)
X = a.X.tocsr().astype(np.float32)
lib = np.asarray(X.sum(1)).ravel()
scale = np.divide(10000.0, lib, out=np.zeros_like(lib, dtype=float), where=lib > 0)
Xn = X.multiply(scale[:, None]).tocsr()
Xn.data = np.log1p(Xn.data).astype(np.float32)
genes = np.asarray(a.var_names.astype(str))
gene_to_i = {g: i for i, g in enumerate(genes)}
gs = pd.read_csv(TAB / 'program_gene_sets_all.csv')
gs['gene'] = gs.gene.astype(str)
det = np.asarray((X > 0).mean(0)).ravel()
sets = {}
coverage = []
for prog, z in gs.groupby('program', sort=False):
    listed = list(dict.fromkeys(z.gene))
    present = [g for g in listed if g in gene_to_i and det[gene_to_i[g]] >= 0.005]
    coverage.append({'program': prog, 'listed_genes': len(listed), 'panel_genes': sum((g in gene_to_i for g in listed)), 'used_genes': len(present), 'genes': ';'.join(present)})
    if len(present) >= 5:
        sets[prog] = present
pd.DataFrame(coverage).to_csv(TAB / 'program_gene_coverage.csv', index=False)
programs = list(sets)
print('PROGRAMS RETAINED', len(programs), programs, flush=True)
if len(programs) < 3:
    raise RuntimeError('Too few gene programs overlap the Xenium panel')
sample = obs.sample_id.to_numpy()
cond = obs.condition.to_numpy()
sex = obs.sex.to_numpy()
ctype = obs.deconv_celltype.to_numpy()
air = cond == 'Air'
scores = np.zeros((a.n_obs, len(programs)), np.float32)
score_rows = []
print('REFERENCE STANDARDIZATION', flush=True)
groups = list(pd.DataFrame({'sex': sex, 'cell_type': ctype}).drop_duplicates().itertuples(index=False, name=None))
for j, prog in enumerate(programs):
    inds = np.array([gene_to_i[g] for g in sets[prog]], int)
    for sx, ct in groups:
        m = (sex == sx) & (ctype == ct)
        ref = m & air
        if ref.sum() < 50:
            ref = (sex == sx) & air
        xr = Xn[ref][:, inds]
        mu = np.asarray(xr.mean(0)).ravel()
        sd = np.sqrt(np.maximum(np.asarray(xr.power(2).mean(0)).ravel() - mu * mu, 0.0001))
        xx = Xn[m][:, inds].toarray()
        z = np.clip((xx - mu) / sd, -3, 3).mean(1)
        scores[m, j] = z.astype(np.float32)
    score_rows.append({'program': prog, 'n_genes': len(inds), 'mean_score': float(scores[:, j].mean()), 'sd_score': float(scores[:, j].std())})
pd.DataFrame(score_rows).to_csv(TAB / 'program_score_summary.csv', index=False)
print('SPATIAL SMOOTHING', flush=True)
xy = np.asarray(a.obsm['spatial'], float)
smooth = np.zeros_like(scores)
for sid in SAMPLE_ORDER:
    ii = np.where(sample == sid)[0]
    k = min(30, len(ii))
    nn = NearestNeighbors(n_neighbors=k, n_jobs=-1).fit(xy[ii])
    nei = nn.kneighbors(return_distance=False)
    smooth[ii] = scores[ii[nei]].mean(1)
threshold_rows = []
positive = np.zeros_like(smooth, dtype=bool)
exceed = np.full_like(smooth, -np.inf)
for sx in ['Male', 'Female']:
    ref = (sex == sx) & air
    for j, p in enumerate(programs):
        vals = smooth[ref, j]
        qs = np.quantile(vals, [0.9, 0.95, 0.975])
        threshold_rows.append({'sex': sx, 'program': p, 'q90': qs[0], 'q95': qs[1], 'q975': qs[2], 'n_air_cells': ref.sum()})
        mm = sex == sx
        positive[mm, j] = smooth[mm, j] > qs[1]
        denom = max(float(np.std(vals)), 0.05)
        exceed[mm, j] = (smooth[mm, j] - qs[1]) / denom
thr = pd.DataFrame(threshold_rows)
thr.to_csv(TAB / 'sex_matched_air_thresholds.csv', index=False)
primary = np.full(a.n_obs, 'Background', object)
anypos = positive.any(1)
win = np.argmax(np.where(positive, exceed, -np.inf), axis=1)
primary[anypos] = np.asarray(programs)[win[anypos]]
for j, p in enumerate(programs):
    obs[f'program_{p}'] = smooth[:, j]
    obs[f'zone_{p}'] = positive[:, j]
obs['program_zone'] = pd.Categorical(primary, categories=['Background'] + programs)
print('SAMPLE STATISTICS', flush=True)
meta = obs[['sample_id', 'condition', 'sex']].drop_duplicates().set_index('sample_id').loc[SAMPLE_ORDER].reset_index()
burden = []
for _, r in meta.iterrows():
    ii = sample == r.sample_id
    for j, p in enumerate(programs):
        burden.append({'sample_id': r.sample_id, 'condition': r.condition, 'sex': r.sex, 'program': p, 'mean_score': float(smooth[ii, j].mean()), 'positive_fraction': float(positive[ii, j].mean()), 'n_cells': int(ii.sum())})
burden = pd.DataFrame(burden)
burden.to_csv(TAB / 'sample_program_burden.csv', index=False)
stats = []
for p in programs:
    z = burden[burden.program == p]
    for metric in ['mean_score', 'positive_fraction']:
        eff, pv, np_ = exact_perm(z, metric)
        stats.append({'program': p, 'metric': metric, 'bpd_minus_air': eff, 'p_exact_sex_stratified': pv, 'n_permutations': np_, 'air_mean': z[z.condition == 'Air'][metric].mean(), 'bpd_mean': z[z.condition == 'Hyperoxia'][metric].mean()})
stats = pd.DataFrame(stats)
stats['fdr_within_metric'] = stats.groupby('metric')['p_exact_sex_stratified'].transform(bh)
stats.to_csv(TAB / 'program_group_statistics.csv', index=False)
zone_sample = []
for _, r in meta.iterrows():
    ii = sample == r.sample_id
    vc = pd.Series(primary[ii]).value_counts(normalize=True)
    for z in ['Background'] + programs:
        zone_sample.append({'sample_id': r.sample_id, 'condition': r.condition, 'sex': r.sex, 'zone': z, 'fraction': float(vc.get(z, 0))})
zone_sample = pd.DataFrame(zone_sample)
zone_sample.to_csv(TAB / 'sample_primary_zone_proportions.csv', index=False)
zs = []
for z in programs:
    q = zone_sample[zone_sample.zone == z]
    eff, pv, np_ = exact_perm(q, 'fraction')
    zs.append({'zone': z, 'bpd_minus_air': eff, 'p_exact_sex_stratified': pv, 'n_permutations': np_, 'air_mean': q[q.condition == 'Air'].fraction.mean(), 'bpd_mean': q[q.condition == 'Hyperoxia'].fraction.mean()})
zs = pd.DataFrame(zs)
zs['fdr'] = bh(zs.p_exact_sex_stratified)
zs.to_csv(TAB / 'primary_zone_group_statistics.csv', index=False)

def composition_table(key):
    rows = []
    vals = obs[key].astype(str).to_numpy()
    for condition in ['Air', 'Hyperoxia']:
        cc = cond == condition
        for level in sorted(pd.unique(vals)):
            mm = cc & (vals == level)
            if mm.sum() < 10:
                continue
            for j, p in enumerate(programs):
                rows.append({'condition': condition, key: level, 'program': p, 'mean_score': float(smooth[mm, j].mean()), 'positive_fraction': float(positive[mm, j].mean()), 'n_cells': int(mm.sum())})
    return pd.DataFrame(rows)
by_niche = composition_table('niche')
by_niche.to_csv(TAB / 'programs_by_existing_niche.csv', index=False)
by_ct = composition_table('deconv_celltype')
by_ct.to_csv(TAB / 'programs_by_celltype.csv', index=False)
co = np.zeros((len(programs), len(programs)))
for i in range(len(programs)):
    for j in range(len(programs)):
        union = np.logical_or(positive[:, i], positive[:, j]).sum()
        co[i, j] = np.logical_and(positive[:, i], positive[:, j]).sum() / union if union else 0
pd.DataFrame(co, index=programs, columns=programs).to_csv(TAB / 'program_coactivation_jaccard.csv')
print('FIGURES', flush=True)
mat = burden.pivot(index='program', columns='sample_id', values='positive_fraction').reindex(index=programs, columns=SAMPLE_ORDER)
save_heat(mat, 'Spatial-program positive fraction (Air-reference q95)', FIG / '01_program_burden_heatmap.png', cmap='mako', center=None, figsize=(11, max(7, len(programs) * 0.35)))
s = stats[stats.metric == 'positive_fraction'].sort_values('bpd_minus_air')
fig, ax = plt.subplots(figsize=(7, max(5, len(s) * 0.3)))
col = np.where(s.fdr_within_metric < 0.05, '#D62728', '#777777')
ax.barh(s.program, s.bpd_minus_air, color=col)
ax.axvline(0, color='black', lw=0.8)
ax.set_xlabel('Hyperoxia - Air fraction')
ax.set_title('Spatial-program burden effect (sample-level)')
for y, (_, r) in enumerate(s.iterrows()):
    ax.text(r.bpd_minus_air, y, f'  q={r.fdr_within_metric:.3g}', va='center', fontsize=7)
fig.tight_layout()
fig.savefig(FIG / '02_program_effects.png', dpi=300)
plt.close(fig)
zm = zone_sample.pivot(index='sample_id', columns='zone', values='fraction').reindex(SAMPLE_ORDER).fillna(0)
ordcols = ['Background'] + [p for p in programs if zm[p].sum() > 0]
palette = ['#D9D9D9'] + list(sns.color_palette('husl', len(ordcols) - 1))
fig, ax = plt.subplots(figsize=(13, 6))
bottom = np.zeros(len(zm))
for c, color in zip(ordcols, palette):
    ax.bar(zm.index, zm[c], bottom=bottom, label=c, color=color, width=0.85)
    bottom += zm[c].to_numpy()
ax.set_ylabel('Cell fraction')
ax.set_title('Mutually exclusive dominant spatial-program zones')
ax.tick_params(axis='x', rotation=45)
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=7)
fig.tight_layout()
fig.savefig(FIG / '03_primary_zone_stacked_bars.png', dpi=300)
plt.close(fig)
save_heat(pd.DataFrame(co, index=programs, columns=programs), 'Program-zone coactivation (Jaccard)', FIG / '04_program_coactivation.png', cmap='rocket_r', center=None, figsize=(12, 10))
for dat, key, name in [(by_niche, 'niche', 'niche'), (by_ct, 'deconv_celltype', 'celltype')]:
    aa = dat[dat.condition == 'Air'].pivot(index=key, columns='program', values='positive_fraction')
    bb = dat[dat.condition == 'Hyperoxia'].pivot(index=key, columns='program', values='positive_fraction')
    diff = bb.subtract(aa, fill_value=np.nan).reindex(columns=programs)
    save_heat(diff, f'Hyperoxia - Air program-positive fraction by {name}', FIG / f'05_programs_by_{name}_heatmap.png', figsize=(max(11, len(programs) * 0.6), max(6, len(diff) * 0.35)))
cat_order = ['Background'] + programs
cmap = dict(zip(cat_order, ['#D9D9D9'] + list(sns.color_palette('husl', len(programs)))))
fig, axs = plt.subplots(3, 4, figsize=(16, 12))
for ax, sid in zip(axs.flat, SAMPLE_ORDER):
    ii = np.where(sample == sid)[0]
    for z in cat_order:
        jj = ii[primary[ii] == z]
        if len(jj):
            ax.scatter(xy[jj, 0], xy[jj, 1], s=0.25, c=[cmap[z]], rasterized=True, label=z)
    ax.set_title(f"{sid} | {obs.loc[obs.sample_id == sid, 'condition'].iloc[0]}")
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.axis('off')
handles = [plt.Line2D([0], [0], marker='o', ls='', color=cmap[z], label=z, markersize=5) for z in cat_order if np.any(primary == z)]
fig.legend(handles=handles, bbox_to_anchor=(1.005, 0.5), loc='center left', fontsize=7)
fig.suptitle('Dominant spatial-program zones', y=0.995)
fig.tight_layout(rect=[0, 0, 0.88, 0.98])
fig.savefig(FIG / '06_spatial_primary_zones.png', dpi=300)
plt.close(fig)
top = s.sort_values('bpd_minus_air', ascending=False).program.head(min(6, len(programs))).tolist()
for p in top:
    j = programs.index(p)
    lo, hi = np.quantile(smooth[:, j], [0.02, 0.98])
    fig, axs = plt.subplots(3, 4, figsize=(15, 11))
    for ax, sid in zip(axs.flat, SAMPLE_ORDER):
        ii = np.where(sample == sid)[0]
        im = ax.scatter(xy[ii, 0], xy[ii, 1], c=smooth[ii, j], s=0.25, cmap='inferno', vmin=lo, vmax=hi, rasterized=True)
        ax.set_title(sid)
        ax.set_aspect('equal')
        ax.invert_yaxis()
        ax.axis('off')
    fig.colorbar(im, ax=axs.ravel().tolist(), shrink=0.55, label='Air-referenced smoothed score')
    fig.suptitle(p, y=0.99)
    fig.savefig(FIG / f'07_spatial_{p}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
print('SAVE OBJECTS', flush=True)
a.uns['multizone_programs'] = {'programs': programs, 'definition': 'sex- and cell-type-matched Air z score, 30-cell spatial smoothing; zone threshold=sex-matched Air q95', 'sample_order': SAMPLE_ORDER}
a.write_h5ad(OBJ / 'ST_12samples_multizone_programs.h5ad', compression='gzip')
keep = ['sample_id', 'condition', 'sex', 'deconv_celltype', 'niche', 'program_zone'] + [f'program_{p}' for p in programs] + [f'zone_{p}' for p in programs]
out = obs[keep].copy()
out.insert(0, 'cell_id', obs.index.astype(str))
out.to_csv(TAB / 'cell_program_annotations.csv.gz', index=False, compression='gzip')
for sid in SAMPLE_ORDER:
    q = out[out.sample_id == sid].copy()
    q.to_csv(XEN / f'{sid}_cell_program_annotations.csv', index=False)
pd.DataFrame({'program': programs, 'top6_spatial_maps': [p in top for p in programs]}).to_csv(TAB / 'retained_programs.csv', index=False)
print('DONE', flush=True)
