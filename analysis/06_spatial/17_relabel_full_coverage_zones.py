# Analysis: 06_spatial
# Purpose: 17 relabel full coverage zones
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Program labels are based on differential enrichment across zones, not raw scale.

from pathlib import Path
from itertools import combinations, product
import os
import numpy as np, pandas as pd, scanpy as sc
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
ROOT = Path('data/server/BPD_HUAIAN')
PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#6A3D9A', '#B15928', '#1B9E77', '#E7298A', '#66A61E', '#E6AB02', '#A6761D', '#1F78B4']
SAMPLES = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gxz12', 'gcz13', 'gcz14', 'gcz15']

def exact_perm(tab, col):
    obs = tab.groupby('condition')[col].mean()
    effect = float(obs['Hyperoxia'] - obs['Air'])
    sels = list(combinations(range(6), 3))
    arrays = []
    for sx in ['Male', 'Female']:
        arrays.append(tab[tab.sex == sx].sort_values(['condition', 'sample_id'])[col].to_numpy())
    null = []
    for a, b in product(sels, sels):
        ds = []
        for v, sel in [(arrays[0], a), (arrays[1], b)]:
            m = np.zeros(6, bool)
            m[list(sel)] = True
            ds.append(v[m].mean() - v[~m].mean())
        null.append(np.mean(ds))
    return (effect, float(np.mean(np.abs(null) >= abs(effect) - 1e-12)))

def semantic_catalog(out):
    old = pd.read_csv(out / 'tables/zone_catalog.csv')
    pm = pd.read_csv(out / 'tables/zone_program_profiles.csv', index_col=0)
    cm = pd.read_csv(out / 'tables/zone_celltype_profiles.csv', index_col=0)
    pz = (pm - pm.mean(0)) / (pm.std(0) + 1e-08)
    rows = []
    for _, r in old.sort_values('zone_id').iterrows():
        oldlab = r.zone_label
        pv = pz.loc[oldlab].sort_values(ascending=False)
        cv = cm.loc[oldlab].sort_values(ascending=False)
        prog = 'Low_program_activity' if pv.iloc[0] < 0 else pv.index[0]
        cell = cv.index[0]
        new = f"{r.zone_id}_{prog}_{cell.replace(' ', '_').replace('/', '_')}"
        rows.append({'cluster': int(r.cluster), 'fraction': r.fraction, 'zone_id': r.zone_id, 'zone_label': new, 'top_program': prog, 'top_programs': '; '.join((f'{x} (z={pv[x]:.2f})' for x in pv.index[:3])), 'top_celltype': cell, 'top_celltypes': '; '.join((f'{x} ({cv[x]:.2f})' for x in cv.index[:3])), 'previous_zone_label': oldlab})
    cat = pd.DataFrame(rows)
    mapping = dict(zip(cat.previous_zone_label, cat.zone_label))
    pm.index = [mapping[x] for x in pm.index]
    cm.index = [mapping[x] for x in cm.index]
    cat.to_csv(out / 'tables/zone_catalog.csv', index=False)
    pm.to_csv(out / 'tables/zone_program_profiles.csv')
    cm.to_csv(out / 'tables/zone_celltype_profiles.csv')
    return (cat, mapping, pm, cm)

def heatmaps(cat, pm, cm, out):
    order = cat.zone_label.tolist()
    pm = pm.reindex(order)
    cm = cm.reindex(order)
    pz = (pm - pm.mean(0)) / (pm.std(0) + 1e-08)
    fig, ax = plt.subplots(figsize=(max(10, len(pm.columns) * 0.55), max(5, len(cat) * 0.44)))
    sns.heatmap(pz, cmap='vlag', center=0, ax=ax)
    ax.set_title('Zone-discriminating spatial programs')
    ax.set_xlabel('')
    ax.set_ylabel('')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(out / 'figures/01_zone_program_heatmap.png', dpi=350)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(max(10, len(cm.columns) * 0.55), max(5, len(cat) * 0.44)))
    sns.heatmap(cm, cmap='mako', ax=ax)
    ax.set_title('Zone neighbourhood cell composition')
    ax.set_xlabel('')
    ax.set_ylabel('')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(out / 'figures/02_zone_celltype_heatmap.png', dpi=350)
    plt.close(fig)

def plot_all(obs, xy, group_key, order, cat, out, title, ncol):
    colors = dict(zip(cat.zone_label, PALETTE[:len(cat)]))
    groups = obs[group_key].astype(str).to_numpy()
    zones = obs.full_coverage_zone.astype(str).to_numpy()
    nrow = int(np.ceil(len(order) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4 * ncol, 4 * nrow))
    axs = np.atleast_1d(axs).ravel()
    for ax, g in zip(axs, order):
        ii = np.where(groups == g)[0]
        for z in cat.zone_label:
            jj = ii[zones[ii] == z]
            if len(jj):
                ax.scatter(xy[jj, 0], xy[jj, 1], s=0.42, c=colors[z], linewidths=0, rasterized=True)
        ax.set_title(g)
        ax.set_aspect('equal')
        ax.invert_yaxis()
        ax.axis('off')
        fi, ai = plt.subplots(figsize=(8, 7))
        for z in cat.zone_label:
            jj = ii[zones[ii] == z]
            if len(jj):
                ai.scatter(xy[jj, 0], xy[jj, 1], s=0.65, c=colors[z], linewidths=0, rasterized=True, label=z)
        ai.set_title(f'{title}: {g}')
        ai.set_aspect('equal')
        ai.invert_yaxis()
        ai.axis('off')
        ai.legend(bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=6, markerscale=6)
        fi.tight_layout()
        fi.savefig(out / f'figures/{g}_full_coverage_zones.png', dpi=350, bbox_inches='tight')
        plt.close(fi)
    for ax in axs[len(order):]:
        ax.axis('off')
    handles = [plt.Line2D([0], [0], marker='o', ls='', color=colors[z], label=z, markersize=6) for z in cat.zone_label]
    fig.legend(handles=handles, bbox_to_anchor=(0.995, 0.5), loc='center left', fontsize=7)
    fig.suptitle(title, y=0.995)
    fig.tight_layout(rect=[0, 0, 0.82, 0.98])
    fig.savefig(out / 'figures/00_all_sections_full_coverage_zones.png', dpi=350)
    plt.close(fig)

def stack(prop, index, order, cat, out, title, filename):
    mat = prop.pivot(index=index, columns='zone', values='fraction').reindex(order)[cat.zone_label]
    fig, ax = plt.subplots(figsize=(14, 6))
    bottom = np.zeros(len(mat))
    for z, c in zip(cat.zone_label, PALETTE):
        ax.bar(mat.index, mat[z], bottom=bottom, label=z, color=c)
        bottom += mat[z].to_numpy()
    ax.set_ylim(0, 1)
    ax.set_ylabel('Cell fraction')
    ax.set_title(title)
    ax.tick_params(axis='x', rotation=45)
    ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=6)
    fig.tight_layout()
    fig.savefig(out / 'figures' / filename, dpi=350)
    plt.close(fig)

def process_mouse():
    out = ROOT / 'ST/ST_analysis/full_coverage_zones'
    path = out / 'objects/ST_12samples_full_coverage_zones.h5ad'
    a = sc.read_h5ad(path)
    cat, mapping, pm, cm = semantic_catalog(out)
    old = a.obs.full_coverage_zone.astype(str)
    new = old.map(mapping)
    a.obs['full_coverage_zone'] = pd.Categorical(new, categories=cat.zone_label)
    colors = dict(zip(cat.zone_label, PALETTE[:len(cat)]))
    a.uns['full_coverage_zones']['palette'] = colors
    meta = a.obs[['sample_id', 'condition', 'sex']].drop_duplicates().set_index('sample_id').loc[SAMPLES].reset_index()
    groups = a.obs.sample_id.astype(str).to_numpy()
    zones = a.obs.full_coverage_zone.astype(str).to_numpy()
    rows = []
    for r in meta.itertuples():
        vc = pd.Series(zones[groups == r.sample_id]).value_counts(normalize=True)
        for z in cat.zone_label:
            rows.append({'sample_id': r.sample_id, 'condition': r.condition, 'sex': r.sex, 'zone': z, 'fraction': vc.get(z, 0)})
    prop = pd.DataFrame(rows)
    prop.to_csv(out / 'tables/sample_zone_proportions.csv', index=False)
    stats = []
    for z, q in prop.groupby('zone'):
        e, p = exact_perm(q, 'fraction')
        stats.append({'zone': z, 'Hyperoxia_minus_Air': e, 'p_exact_sex_stratified': p})
    stats = pd.DataFrame(stats)
    stats['BH_FDR'] = multipletests(stats.p_exact_sex_stratified, method='fdr_bh')[1]
    stats.to_csv(out / 'tables/zone_group_statistics.csv', index=False)
    heatmaps(cat, pm, cm, out)
    plot_all(a.obs, np.asarray(a.obsm['spatial']), 'sample_id', SAMPLES, cat, out, 'Mouse full-coverage spatial zones (k=10)', 4)
    stack(prop, 'sample_id', SAMPLES, cat, out, 'Mouse full-coverage zone composition', '03_sample_zone_stacked_bars.png')
    ex = pd.DataFrame({'cell_id': a.obs.index.astype(str), 'sample_id': groups, 'full_coverage_zone': zones, 'zone_color': [colors[z] for z in zones]})
    ex.to_csv(out / 'tables/cell_zone_annotations.csv.gz', index=False, compression='gzip')
    for g in SAMPLES:
        ex[ex.sample_id == g].to_csv(out / f'xenium_explorer/{g}_full_coverage_zones.csv', index=False)
    tmp = path.with_suffix('.tmp.h5ad')
    a.write_h5ad(tmp, compression='gzip')
    os.replace(tmp, path)
    print('MOUSE RELABEL DONE', flush=True)

def process_human():
    out = ROOT / 'public_st_human/bpd_analysis/full_coverage_zones'
    path = out / 'objects/GSE297945_BPD_full_coverage_zones.h5ad'
    a = sc.read_h5ad(path)
    cat, mapping, pm, cm = semantic_catalog(out)
    old = a.obs.full_coverage_zone.astype(str)
    new = old.map(mapping)
    a.obs['full_coverage_zone'] = pd.Categorical(new, categories=cat.zone_label)
    colors = dict(zip(cat.zone_label, PALETTE[:len(cat)]))
    a.uns['full_coverage_zones']['palette'] = colors
    order = a.obs[['sample_section']].drop_duplicates().sample_section.astype(str).tolist()
    groups = a.obs.sample_section.astype(str).to_numpy()
    zones = a.obs.full_coverage_zone.astype(str).to_numpy()
    rows = []
    for g in order:
        m = groups == g
        vc = pd.Series(zones[m]).value_counts(normalize=True)
        sid = a.obs.loc[m, 'sample_id'].iloc[0]
        diag = a.obs.loc[m, 'diagnosis'].iloc[0]
        for z in cat.zone_label:
            rows.append({'sample_section': g, 'sample_id': sid, 'diagnosis': diag, 'zone': z, 'fraction': vc.get(z, 0)})
    prop = pd.DataFrame(rows)
    prop.to_csv(out / 'tables/section_zone_proportions.csv', index=False)
    heatmaps(cat, pm, cm, out)
    plot_all(a.obs, np.asarray(a.obsm['spatial']), 'sample_section', order, cat, out, 'Human BPD full-coverage spatial zones (k=12)', 3)
    stack(prop, 'sample_section', order, cat, out, 'Human BPD full-coverage zone composition', '03_section_zone_stacked_bars.png')
    ex = pd.DataFrame({'cell_id': a.obs.index.astype(str), 'sample_section': groups, 'full_coverage_zone': zones, 'zone_color': [colors[z] for z in zones]})
    ex.to_csv(out / 'tables/cell_zone_annotations.csv.gz', index=False, compression='gzip')
    for g in order:
        ex[ex.sample_section == g].to_csv(out / f'xenium_explorer/{g}_full_coverage_zones.csv', index=False)
    tmp = path.with_suffix('.tmp.h5ad')
    a.write_h5ad(tmp, compression='gzip')
    os.replace(tmp, path)
    print('HUMAN RELABEL DONE', flush=True)
if __name__ == '__main__':
    process_mouse()
    process_human()
    print('ALL RELABEL DONE', flush=True)
