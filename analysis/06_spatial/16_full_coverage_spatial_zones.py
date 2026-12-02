# Analysis: 06_spatial
# Purpose: 16 full coverage spatial zones
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Equal total weight for biological programs and cellular composition.
        # individual Xenium-centroid map with readable legend
    # row z-score emphasizes the program identity of each zone.
    # proportions and sample-level exact tests
    # stacked composition
    # Conserved program scoring from the same gene sets; within-cell-type z scoring avoids cell identity dominating programs.
    # Spatially smooth program state inside each physical section.

from pathlib import Path
from itertools import combinations, product
import warnings, json, gc
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, scanpy as sc
from scipy import sparse
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import silhouette_score, calinski_harabasz_score
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
from matplotlib.colors import ListedColormap
ROOT = Path('data/server/BPD_HUAIAN')
MOUSE_IN = ROOT / 'ST/ST_analysis/multizone_programs/objects/ST_12samples_multizone_programs.h5ad'
HUMAN_IN = ROOT / 'public_st_human/bpd_analysis/objects/GSE297945_BPD_deconvolved_niches_stress.h5ad'
MOUSE_OUT = ROOT / 'ST/ST_analysis/full_coverage_zones'
HUMAN_OUT = ROOT / 'public_st_human/bpd_analysis/full_coverage_zones'
PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#6A3D9A', '#B15928', '#1B9E77', '#E7298A', '#66A61E', '#E6AB02', '#A6761D', '#1F78B4']
SAMPLES = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gxz12', 'gcz13', 'gcz14', 'gcz15']
np.random.seed(20261008)

def dirs(out):
    for x in [out, out / 'tables', out / 'figures', out / 'objects', out / 'xenium_explorer']:
        x.mkdir(parents=True, exist_ok=True)

def bh(p):
    return multipletests(np.asarray(p, float), method='fdr_bh')[1]

def exact_perm(tab, col):
    obs = tab.groupby('condition')[col].mean()
    effect = float(obs['Hyperoxia'] - obs['Air'])
    sels = list(combinations(range(6), 3))
    arr = []
    for sx in ['Male', 'Female']:
        arr.append(tab[tab.sex == sx].sort_values(['condition', 'sample_id'])[col].to_numpy())
    null = []
    for a, b in product(sels, sels):
        d = []
        for v, sel in [(arr[0], a), (arr[1], b)]:
            m = np.zeros(6, bool)
            m[list(sel)] = True
            d.append(v[m].mean() - v[~m].mean())
        null.append(np.mean(d))
    return (effect, float(np.mean(np.abs(null) >= abs(effect) - 1e-12)))

def local_composition(xy, ctype, categories, k=30):
    nn = NearestNeighbors(n_neighbors=min(k, len(xy)), n_jobs=-1).fit(xy)
    nei = nn.kneighbors(return_distance=False)
    codes = pd.Categorical(ctype, categories=categories).codes
    out = np.zeros((len(xy), len(categories)), np.float32)
    for j in range(len(categories)):
        out[:, j] = (codes[nei] == j).mean(1)
    return out

def choose_k_fit_predict(program, composition, seed=1):
    rng = np.random.default_rng(seed)
    n = len(program)
    tr = rng.choice(n, min(n, 120000), replace=False)
    ps = StandardScaler().fit(program[tr])
    cs = StandardScaler().fit(np.sqrt(composition[tr] + 1e-06))

    def tf(ii):
        p = np.clip(ps.transform(program[ii]), -4, 4) / np.sqrt(program.shape[1])
        c = np.clip(cs.transform(np.sqrt(composition[ii] + 1e-06)), -4, 4) / np.sqrt(composition.shape[1])
        return np.hstack([p, c]).astype(np.float32)
    train = tf(tr)
    ev = rng.choice(len(train), min(3000, len(train)), replace=False)
    metrics = []
    models = {}
    for k in range(10, 15):
        model = MiniBatchKMeans(k, random_state=seed, n_init=10, batch_size=8192, max_iter=300, reassignment_ratio=0.002).fit(train)
        lab = model.labels_
        sil = silhouette_score(train[ev], lab[ev], metric='euclidean', sample_size=None)
        ch = calinski_harabasz_score(train[ev], lab[ev])
        prev = np.bincount(lab, minlength=k) / len(lab)
        metrics.append({'k': k, 'silhouette': sil, 'calinski_harabasz': ch, 'minimum_cluster_fraction': prev.min()})
        models[k] = model
    mt = pd.DataFrame(metrics)
    eligible = mt[mt.minimum_cluster_fraction >= 0.01]
    if len(eligible) == 0:
        eligible = mt
    best = int(eligible.sort_values(['silhouette', 'calinski_harabasz'], ascending=False).iloc[0].k)
    model = models[best]
    labels = np.empty(n, np.int16)
    for st in range(0, n, 100000):
        labels[st:st + 100000] = model.predict(tf(np.arange(st, min(st + 100000, n))))
    return (labels, best, mt, ps, cs, model)

def majority_smooth(labels, xy, groups, k=15):
    out = labels.copy()
    for g in pd.unique(groups):
        ii = np.where(groups == g)[0]
        nn = NearestNeighbors(n_neighbors=min(k, len(ii)), n_jobs=-1).fit(xy[ii])
        nei = nn.kneighbors(return_distance=False)
        sub = labels[ii]
        vote = np.empty(len(ii), labels.dtype)
        for r in range(len(ii)):
            vote[r] = np.bincount(sub[nei[r]]).argmax()
        out[ii] = vote
    return out

def zone_catalog(labels, program, program_names, comp, ct_names, group_ids, meta):
    rows = []
    for c in sorted(np.unique(labels)):
        m = labels == c
        pm = program[m].mean(0)
        cm = comp[m].mean(0)
        pi = np.argsort(-pm)[:3]
        ci = np.argsort(-cm)[:3]
        rows.append({'cluster': int(c), 'fraction': m.mean(), 'top_program': program_names[pi[0]], 'top_programs': '; '.join((f'{program_names[i]} ({pm[i]:.2f})' for i in pi)), 'top_celltype': ct_names[ci[0]], 'top_celltypes': '; '.join((f'{ct_names[i]} ({cm[i]:.2f})' for i in ci))})
    cat = pd.DataFrame(rows).sort_values(['top_program', 'top_celltype', 'cluster']).reset_index(drop=True)
    cat['zone_id'] = [f'Zone{i + 1:02d}' for i in range(len(cat))]
    cat['zone_label'] = cat.zone_id + '_' + cat.top_program + '_' + cat.top_celltype.str.replace(' ', '_', regex=False).str.replace('/', '_', regex=False)
    mapping = dict(zip(cat.cluster, cat.zone_label))
    return (cat, mapping)

def plot_maps(obs, xy, group_key, order, zone_col, catalog, out, title, ncol=4):
    n = len(order)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4 * ncol, 4 * nrow))
    axs = np.atleast_1d(axs).ravel()
    color = dict(zip(catalog.zone_label, PALETTE[:len(catalog)]))
    for ax, g in zip(axs, order):
        ii = np.where(obs[group_key].astype(str).to_numpy() == g)[0]
        for z in catalog.zone_label:
            jj = ii[obs.iloc[ii][zone_col].astype(str).to_numpy() == z]
            if len(jj):
                ax.scatter(xy[jj, 0], xy[jj, 1], s=0.35, c=color[z], rasterized=True, linewidths=0)
        ax.set_title(g)
        ax.set_aspect('equal')
        ax.invert_yaxis()
        ax.axis('off')
        fi, ai = plt.subplots(figsize=(8, 7))
        for z in catalog.zone_label:
            jj = ii[obs.iloc[ii][zone_col].astype(str).to_numpy() == z]
            if len(jj):
                ai.scatter(xy[jj, 0], xy[jj, 1], s=0.55, c=color[z], rasterized=True, linewidths=0, label=z)
        ai.set_title(f'{title}: {g}')
        ai.set_aspect('equal')
        ai.invert_yaxis()
        ai.axis('off')
        ai.legend(bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=6, markerscale=6)
        fi.tight_layout()
        fi.savefig(out / 'figures' / f'{g}_full_coverage_zones.png', dpi=350, bbox_inches='tight')
        plt.close(fi)
    for ax in axs[n:]:
        ax.axis('off')
    handles = [plt.Line2D([0], [0], marker='o', ls='', color=color[z], label=z, markersize=6) for z in catalog.zone_label]
    fig.legend(handles=handles, bbox_to_anchor=(0.995, 0.5), loc='center left', fontsize=7)
    fig.suptitle(title, y=0.995)
    fig.tight_layout(rect=[0, 0, 0.83, 0.98])
    fig.savefig(out / 'figures' / '00_all_sections_full_coverage_zones.png', dpi=350)
    plt.close(fig)

def heatmaps(catalog, program, program_names, comp, ct_names, labels, out):
    order = catalog.cluster.to_list()
    pm = []
    cm = []
    for c in order:
        m = labels == c
        pm.append(program[m].mean(0))
        cm.append(comp[m].mean(0))
    pm = pd.DataFrame(pm, index=catalog.zone_label, columns=program_names)
    cm = pd.DataFrame(cm, index=catalog.zone_label, columns=ct_names)
    pz = (pm - pm.mean(0)) / (pm.std(0) + 1e-06)
    fig, ax = plt.subplots(figsize=(max(9, len(program_names) * 0.55), max(5, len(catalog) * 0.42)))
    sns.heatmap(pz, cmap='vlag', center=0, ax=ax)
    ax.set_title('Zone program profiles (column z-score)')
    ax.set_xlabel('')
    ax.set_ylabel('')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(out / 'figures' / '01_zone_program_heatmap.png', dpi=300)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(max(10, len(ct_names) * 0.55), max(5, len(catalog) * 0.42)))
    sns.heatmap(cm, cmap='mako', ax=ax)
    ax.set_title('Zone neighbourhood cell composition')
    ax.set_xlabel('')
    ax.set_ylabel('')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    fig.tight_layout()
    fig.savefig(out / 'figures' / '02_zone_celltype_heatmap.png', dpi=300)
    plt.close(fig)
    pm.to_csv(out / 'tables' / 'zone_program_profiles.csv')
    cm.to_csv(out / 'tables' / 'zone_celltype_profiles.csv')

def mouse():
    out = MOUSE_OUT
    dirs(out)
    print('MOUSE READ', flush=True)
    a = sc.read_h5ad(MOUSE_IN)
    obs = a.obs
    xy = np.asarray(a.obsm['spatial'])
    groups = obs.sample_id.astype(str).to_numpy()
    ct = obs.deconv_celltype.astype(str).to_numpy()
    ct_names = sorted(pd.unique(ct))
    program_names = [c.replace('program_', '') for c in obs.columns if c.startswith('program_') and c != 'program_zone']
    program = obs[['program_' + p for p in program_names]].to_numpy(np.float32)
    comp = np.zeros((a.n_obs, len(ct_names)), np.float32)
    print('MOUSE LOCAL COMPOSITION', flush=True)
    for g in SAMPLES:
        ii = np.where(groups == g)[0]
        comp[ii] = local_composition(xy[ii], ct[ii], ct_names, 30)
    print('MOUSE CLUSTER', flush=True)
    raw, k, metrics, _, _, _ = choose_k_fit_predict(program, comp, 11)
    labels = majority_smooth(raw, xy, groups, 15)
    catalog, mapping = zone_catalog(labels, program, program_names, comp, ct_names, groups, obs)
    zone = np.array([mapping[x] for x in labels], object)
    obs['full_coverage_zone'] = pd.Categorical(zone, categories=catalog.zone_label)
    catalog.to_csv(out / 'tables' / 'zone_catalog.csv', index=False)
    metrics.to_csv(out / 'tables' / 'k_selection_metrics.csv', index=False)
    rows = []
    meta = obs[['sample_id', 'condition', 'sex']].drop_duplicates().set_index('sample_id').loc[SAMPLES].reset_index()
    for r in meta.itertuples():
        ii = groups == r.sample_id
        vc = pd.Series(zone[ii]).value_counts(normalize=True)
        for z in catalog.zone_label:
            rows.append({'sample_id': r.sample_id, 'condition': r.condition, 'sex': r.sex, 'zone': z, 'fraction': vc.get(z, 0)})
    prop = pd.DataFrame(rows)
    prop.to_csv(out / 'tables' / 'sample_zone_proportions.csv', index=False)
    st = []
    for z, q in prop.groupby('zone'):
        e, p = exact_perm(q, 'fraction')
        st.append({'zone': z, 'Hyperoxia_minus_Air': e, 'p_exact_sex_stratified': p})
    st = pd.DataFrame(st)
    st['BH_FDR'] = bh(st.p_exact_sex_stratified)
    st.to_csv(out / 'tables' / 'zone_group_statistics.csv', index=False)
    heatmaps(catalog, program, program_names, comp, ct_names, labels, out)
    plot_maps(obs, xy, 'sample_id', SAMPLES, 'full_coverage_zone', catalog, out, f'Mouse full-coverage spatial zones (k={k})', 4)
    mat = prop.pivot(index='sample_id', columns='zone', values='fraction').reindex(SAMPLES)[catalog.zone_label]
    fig, ax = plt.subplots(figsize=(14, 6))
    bottom = np.zeros(len(mat))
    for z, c in zip(catalog.zone_label, PALETTE):
        ax.bar(mat.index, mat[z], bottom=bottom, label=z, color=c)
        bottom += mat[z].to_numpy()
    ax.set_ylim(0, 1)
    ax.set_ylabel('Cell fraction')
    ax.set_title('Mouse full-coverage zone composition')
    ax.tick_params(axis='x', rotation=45)
    ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=6)
    fig.tight_layout()
    fig.savefig(out / 'figures' / '03_sample_zone_stacked_bars.png', dpi=300)
    plt.close(fig)
    a.uns['full_coverage_zones'] = {'k': k, 'feature_blocks': ['19 spatial programs', '30-neighbour cell composition'], 'palette': dict(zip(catalog.zone_label, PALETTE[:len(catalog)]))}
    a.write_h5ad(out / 'objects' / 'ST_12samples_full_coverage_zones.h5ad', compression='gzip')
    ex = pd.DataFrame({'cell_id': obs.index.astype(str), 'sample_id': groups, 'full_coverage_zone': zone, 'zone_color': [dict(zip(catalog.zone_label, PALETTE))[z] for z in zone]})
    ex.to_csv(out / 'tables' / 'cell_zone_annotations.csv.gz', index=False, compression='gzip')
    for g in SAMPLES:
        ex[ex.sample_id == g].to_csv(out / 'xenium_explorer' / f'{g}_full_coverage_zones.csv', index=False)
    print('MOUSE DONE', k, flush=True)
    return k

def human():
    out = HUMAN_OUT
    dirs(out)
    print('HUMAN READ', flush=True)
    a = sc.read_h5ad(HUMAN_IN)
    obs = a.obs
    xy = np.asarray(a.obsm['spatial'])
    groups = obs.sample_section.astype(str).to_numpy()
    order = obs[['sample_id', 'slide', 'sample_section']].drop_duplicates().sample_section.astype(str).tolist()
    ct = obs.deconv_celltype.astype(str).to_numpy()
    ct_names = sorted(pd.unique(ct))
    local = ['local_' + x.replace('/', '_') for x in ct_names]
    if all((x in obs for x in local)):
        comp = obs[local].to_numpy(np.float32)
    else:
        comp = np.zeros((a.n_obs, len(ct_names)), np.float32)
        for g in order:
            ii = np.where(groups == g)[0]
            comp[ii] = local_composition(xy[ii], ct[ii], ct_names, 30)
    gs = pd.read_csv(ROOT / 'ST/ST_analysis/multizone_programs/tables/program_gene_sets_all.csv')
    gs['gene'] = gs.gene.astype(str).str.upper()
    genes = np.asarray(a.var_names.astype(str))
    gmap = {g.upper(): i for i, g in enumerate(genes)}
    X = a.X.tocsr().astype(np.float32)
    lib = np.asarray(X.sum(1)).ravel()
    X = X.multiply(np.divide(10000.0, lib, out=np.zeros_like(lib, float), where=lib > 0)[:, None]).tocsr()
    X.data = np.log1p(X.data)
    vals = []
    program_names = []
    coverage = []
    for p, z in gs.groupby('program', sort=False):
        use = list(dict.fromkeys((g for g in z.gene if g in gmap)))
        coverage.append({'program': p, 'genes_on_human_panel': len(use), 'genes': ';'.join(use)})
        if len(use) < 3:
            continue
        raw = np.asarray(X[:, [gmap[g] for g in use]].mean(1)).ravel()
        zz = np.zeros(len(raw), np.float32)
        for cell in ct_names:
            m = ct == cell
            sd = raw[m].std()
            zz[m] = (raw[m] - raw[m].mean()) / (sd if sd > 0.01 else 1)
        vals.append(zz)
        program_names.append(p)
    pd.DataFrame(coverage).to_csv(out / 'tables' / 'human_program_gene_coverage.csv', index=False)
    program = np.stack(vals, 1)
    sm = np.zeros_like(program)
    for g in order:
        ii = np.where(groups == g)[0]
        nn = NearestNeighbors(n_neighbors=min(30, len(ii)), n_jobs=-1).fit(xy[ii])
        nei = nn.kneighbors(return_distance=False)
        sm[ii] = program[ii[nei]].mean(1)
    program = sm
    print('HUMAN CLUSTER', len(program_names), 'programs', flush=True)
    raw, k, metrics, _, _, _ = choose_k_fit_predict(program, comp, 29)
    labels = majority_smooth(raw, xy, groups, 15)
    catalog, mapping = zone_catalog(labels, program, program_names, comp, ct_names, groups, obs)
    zone = np.array([mapping[x] for x in labels], object)
    obs['full_coverage_zone'] = pd.Categorical(zone, categories=catalog.zone_label)
    catalog.to_csv(out / 'tables' / 'zone_catalog.csv', index=False)
    metrics.to_csv(out / 'tables' / 'k_selection_metrics.csv', index=False)
    rows = []
    for g in order:
        ii = groups == g
        vc = pd.Series(zone[ii]).value_counts(normalize=True)
        sid = obs.loc[ii, 'sample_id'].iloc[0]
        diag = obs.loc[ii, 'diagnosis'].iloc[0]
        for z in catalog.zone_label:
            rows.append({'sample_section': g, 'sample_id': sid, 'diagnosis': diag, 'zone': z, 'fraction': vc.get(z, 0)})
    prop = pd.DataFrame(rows)
    prop.to_csv(out / 'tables' / 'section_zone_proportions.csv', index=False)
    heatmaps(catalog, program, program_names, comp, ct_names, labels, out)
    plot_maps(obs, xy, 'sample_section', order, 'full_coverage_zone', catalog, out, f'Human BPD full-coverage spatial zones (k={k})', 3)
    mat = prop.pivot(index='sample_section', columns='zone', values='fraction').reindex(order)[catalog.zone_label]
    fig, ax = plt.subplots(figsize=(12, 6))
    bottom = np.zeros(len(mat))
    for z, c in zip(catalog.zone_label, PALETTE):
        ax.bar(mat.index, mat[z], bottom=bottom, label=z, color=c)
        bottom += mat[z].to_numpy()
    ax.set_ylim(0, 1)
    ax.set_ylabel('Cell fraction')
    ax.set_title('Human BPD full-coverage zone composition')
    ax.tick_params(axis='x', rotation=45)
    ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=6)
    fig.tight_layout()
    fig.savefig(out / 'figures' / '03_section_zone_stacked_bars.png', dpi=300)
    plt.close(fig)
    for j, p in enumerate(program_names):
        obs['zone_program_' + p] = program[:, j]
    a.uns['full_coverage_zones'] = {'k': k, 'feature_blocks': [f'{len(program_names)} conserved programs', '30-neighbour cell composition'], 'palette': dict(zip(catalog.zone_label, PALETTE[:len(catalog)]))}
    a.write_h5ad(out / 'objects' / 'GSE297945_BPD_full_coverage_zones.h5ad', compression='gzip')
    ex = pd.DataFrame({'cell_id': obs.index.astype(str), 'sample_section': groups, 'full_coverage_zone': zone, 'zone_color': [dict(zip(catalog.zone_label, PALETTE))[z] for z in zone]})
    ex.to_csv(out / 'tables' / 'cell_zone_annotations.csv.gz', index=False, compression='gzip')
    for g in order:
        ex[ex.sample_section == g].to_csv(out / 'xenium_explorer' / f'{g}_full_coverage_zones.csv', index=False)
    print('HUMAN DONE', k, flush=True)
    return k
if __name__ == '__main__':
    km = mouse()
    gc.collect()
    kh = human()
    print('ALL_DONE', km, kh, flush=True)
