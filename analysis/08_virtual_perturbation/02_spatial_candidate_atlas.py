# Analysis: 08_virtual_perturbation
# Purpose: 02 spatial candidate atlas
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Xenium objects contain per-cell integer transcript counts.
    # Complete enumeration preserves the observed hyperoxia count within each sex stratum.
    # Direction-aware modules allow a '-' prefix.
    # Sample-level distributions, preserving biological replication.
    # Recalculate cross-species score with reported direction.

from __future__ import annotations
import itertools
import json
from pathlib import Path
import anndata as ad
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse, stats
ROOT = Path('data/server/BPD_HUAIAN/candidate_spatial_perturbation_20261019')
INP = ROOT / 'inputs'
TAB = ROOT / 'tables'
FM = ROOT / 'Figure2_mouse_spatial_candidates'
FH = ROOT / 'Figure3_human_spatial_candidates'
for d in (TAB, FM, FH):
    d.mkdir(parents=True, exist_ok=True)
MOUSE_H5AD = Path('data/server/BPD_HUAIAN/ST/ST_analysis/objects/ST_12samples_deconvolved_niches_stress.h5ad')
HUMAN_H5AD = Path('data/server/BPD_HUAIAN/public_st_human/bpd_analysis/objects/GSE297945_BPD_deconvolved_niches_stress.h5ad')
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.titlesize': 9.5, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.3, 'ytick.labelsize': 7.3, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.linewidth': 0.65})
sns.set_style('white')

def save(fig, folder: Path, stem: str, dpi: int=320):
    fig.savefig(folder / f'{stem}.pdf', bbox_inches='tight', facecolor='white')
    fig.savefig(folder / f'{stem}.png', dpi=dpi, bbox_inches='tight', facecolor='white')
    plt.close(fig)

def human_to_mouse(g: str) -> str:
    manual = {'TF': 'Trf', 'FTH1': 'Fth1', 'IGF2BP1': 'Igf2bp1', 'NRP2': 'Nrp2', 'ABLIM1': 'Ablim1', 'LMO7': 'Lmo7', 'LGALS3BP': 'Lgals3bp', 'PATJ': 'Patj', 'BASP1': 'Basp1', 'CFH': 'Cfh', 'INTS9': 'Ints9', 'GIPC1': 'Gipc1', 'HSPA4L': 'Hspa4l', 'SPTAN1': 'Sptan1', 'FLT1': 'Flt1', 'NCALD': 'Ncald', 'GIMAP7': 'Gimap7', 'WFS1': 'Wfs1', 'SUN2': 'Sun2', 'ARMC6': 'Armc6', 'RAPH1': 'Raph1', 'STRN3': 'Strn3', 'SCCPDH': 'Sccpdh', 'APP': 'App', 'ICAM1': 'Icam1', 'SDC4': 'Sdc4', 'COL1A1': 'Col1a1', 'LAMC2': 'Lamc2', 'SPARC': 'Sparc', 'PPIA': 'Ppia', 'TFRC': 'Tfrc', 'STEAP3': 'Steap3', 'SLC11A2': 'Slc11a2', 'FTL': 'Ftl1', 'NCOA4': 'Ncoa4', 'SLC40A1': 'Slc40a1', 'HMOX1': 'Hmox1', 'ACSL4': 'Acsl4', 'SLC7A11': 'Slc7a11', 'GPX4': 'Gpx4', 'GCLC': 'Gclc', 'GCLM': 'Gclm', 'GSR': 'Gsr', 'SRXN1': 'Srxn1', 'PRDX6': 'Prdx6'}
    return manual.get(g, g[:1] + g[1:].lower())
cs = pd.read_csv(INP / 'cross_species_same_direction_candidates_updated.csv')
ct = pd.read_csv(INP / 'cross_tissue_same_direction_candidates.csv')
priority = pd.read_csv(INP / 'priority_candidates_for_validation.csv')
cs['mouse_symbol'] = cs['gene_mouse'].fillna('')
cs.loc[cs['mouse_symbol'].eq(''), 'mouse_symbol'] = cs.loc[cs['mouse_symbol'].eq(''), 'gene'].map(human_to_mouse)
ct['mouse_symbol'] = ct['gene'].map(human_to_mouse)
mechanism_human = ['TF', 'TFRC', 'STEAP3', 'SLC11A2', 'FTH1', 'FTL', 'NCOA4', 'SLC40A1', 'HMOX1', 'ACSL4', 'SLC7A11', 'GPX4', 'GCLC', 'GCLM', 'GSR', 'SRXN1', 'PRDX6', 'FLT1', 'NRP2', 'APP', 'ICAM1', 'SDC4', 'COL1A1', 'SPARC', 'PPIA']
mechanism_mouse = [human_to_mouse(x) for x in mechanism_human]
extended_mouse_program_genes = ['Nqo1', 'Gsta1', 'Sod1', 'Sod2', 'Cat', 'Hif1a', 'Ldha', 'Vegfa', 'Bnip3']
extended_human_program_genes = ['NQO1', 'GSTA1', 'SOD1', 'SOD2', 'CAT', 'HIF1A', 'LDHA', 'VEGFA', 'BNIP3']

def extract_log(adata: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    genes = [g for g in genes if g in adata.var_names]
    if not genes:
        return pd.DataFrame(index=adata.obs_names)
    x = adata[:, genes].X
    if sparse.issparse(x):
        x = x.toarray()
    x = np.asarray(x, dtype=np.float32)
    if np.nanmax(x) > 12 or np.nanmean(np.abs(x - np.round(x))) < 1e-05:
        x = np.log1p(np.maximum(x, 0))
    return pd.DataFrame(x, index=adata.obs_names, columns=genes)

def add_z_modules(expr: pd.DataFrame, modules: dict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    out = pd.DataFrame(index=expr.index)
    cov = []
    for name, genes in modules.items():
        avail = [g for g in genes if g in expr.columns]
        cov.append({'module': name, 'n_requested': len(genes), 'n_measured': len(avail), 'genes_measured': ';'.join(avail)})
        if avail:
            z = expr[avail].copy()
            z = (z - z.mean(axis=0)) / z.std(axis=0).replace(0, np.nan)
            out[name] = z.clip(-5, 5).mean(axis=1).fillna(0)
        else:
            out[name] = np.nan
    return (out, pd.DataFrame(cov))

def mean_summary(obs: pd.DataFrame, expr: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    df = pd.concat([obs[by].reset_index(drop=True), expr.reset_index(drop=True)], axis=1)
    long = df.groupby(by, observed=True)[expr.columns].mean().reset_index().melt(by, var_name='feature', value_name='mean_log_expression')
    return long

def heatmap(summary: pd.DataFrame, row: str, col: str, val: str, title: str, folder: Path, stem: str, figsize=(11, 8), center=None, cmap='vlag'):
    m = summary.pivot_table(index=row, columns=col, values=val, aggfunc='mean')
    if m.empty:
        return
    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(m, cmap=cmap, center=center, robust=True, linewidths=0.15, linecolor='white', ax=ax, cbar_kws={'label': val.replace('_', ' ')})
    ax.set_title(title, loc='left', fontweight='bold', pad=8)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.tick_params(axis='x', rotation=55)
    save(fig, folder, stem)

def spatial_grid(obs: pd.DataFrame, values: pd.Series, sample_col: str, sample_order: list[str], title: str, folder: Path, stem: str, cmap='magma', ncol=4, s=0.12):
    sample_order = [x for x in sample_order if x in set(obs[sample_col].astype(str))]
    nrow = int(np.ceil(len(sample_order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 2.85 * nrow), squeeze=False)
    vals = values.to_numpy(dtype=float)
    good = np.isfinite(vals)
    lo, hi = np.nanquantile(vals[good], [0.02, 0.985]) if good.any() else (0, 1)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = (np.nanmin(vals), np.nanmax(vals) + 1e-06)
    norm = mpl.colors.Normalize(lo, hi)
    for ax, sample in itertools.zip_longest(axes.ravel(), sample_order):
        if sample is None:
            ax.axis('off')
            continue
        idx = obs[sample_col].astype(str).eq(sample).to_numpy()
        order = np.argsort(vals[idx])
        xx = obs.loc[idx, 'x_centroid'].to_numpy()[order]
        yy = obs.loc[idx, 'y_centroid'].to_numpy()[order]
        cc = vals[idx][order]
        ax.scatter(xx, yy, c=cc, s=s, cmap=cmap, norm=norm, linewidths=0, rasterized=True)
        ax.invert_yaxis()
        ax.set_aspect('equal')
        ax.set_title(sample, fontweight='bold')
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.subplots_adjust(top=0.92, right=0.9, left=0.025, bottom=0.03, wspace=0.06, hspace=0.12)
    cax = fig.add_axes([0.925, 0.2, 0.012, 0.58])
    cbar = fig.colorbar(sm, cax=cax)
    cbar.set_label('standardized module score')
    fig.suptitle(title, x=0.01, ha='left', fontweight='bold', fontsize=12)
    save(fig, folder, stem)

def matched_gene_grid(obs, expr, sample_col, samples, genes, title, folder, stem):
    samples = [s for s in samples if s in set(obs[sample_col].astype(str))]
    genes = [g for g in genes if g in expr.columns]
    if not samples or not genes:
        return
    fig, axes = plt.subplots(len(genes), len(samples), figsize=(3.0 * len(samples), 2.45 * len(genes)), squeeze=False)
    for i, gene in enumerate(genes):
        vals = expr[gene].to_numpy()
        pos = vals[vals > 0]
        hi = np.quantile(pos, 0.985) if len(pos) else max(vals.max(), 1)
        norm = mpl.colors.Normalize(0, max(hi, 1e-06))
        for j, sample in enumerate(samples):
            ax = axes[i, j]
            idx = obs[sample_col].astype(str).eq(sample).to_numpy()
            order = np.argsort(vals[idx])
            ax.scatter(obs.loc[idx, 'x_centroid'].to_numpy()[order], obs.loc[idx, 'y_centroid'].to_numpy()[order], c=vals[idx][order], s=0.11, cmap='inferno', norm=norm, linewidths=0, rasterized=True)
            ax.invert_yaxis()
            ax.set_aspect('equal')
            ax.set_xticks([])
            ax.set_yticks([])
            if i == 0:
                ax.set_title(sample, fontweight='bold')
            if j == 0:
                ax.set_ylabel(gene, fontstyle='italic', fontweight='bold')
            for sp in ax.spines.values():
                sp.set_visible(False)
    fig.suptitle(title, x=0.01, ha='left', fontweight='bold', fontsize=12)
    fig.subplots_adjust(top=0.96, wspace=0.02, hspace=0.04)
    save(fig, folder, stem)

def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(ranked, 1)
    return q

def exact_sex_stratified(sample_df: pd.DataFrame, features: list[str]) -> pd.DataFrame:
    sex_groups = []
    for sex, d in sample_df.groupby('sex'):
        ids = list(d.index)
        nh = int((d['condition'] == 'Hyperoxia').sum())
        sex_groups.append((ids, list(itertools.combinations(ids, nh))))
    assignments = []
    for combo in itertools.product(*[x[1] for x in sex_groups]):
        assignments.append(set(itertools.chain.from_iterable(combo)))
    rows = []
    for f in features:
        observed = sample_df.loc[sample_df.condition.eq('Hyperoxia'), f].mean() - sample_df.loc[sample_df.condition.eq('Air'), f].mean()
        null = []
        for hset in assignments:
            lab = sample_df.index.to_series().isin(hset)
            null.append(sample_df.loc[lab, f].mean() - sample_df.loc[~lab, f].mean())
        null = np.asarray(null)
        p = np.mean(np.abs(null) >= abs(observed) - 1e-12)
        rows.append({'feature': f, 'Hyperoxia_minus_Air': observed, 'exact_p': p, 'n_permutations': len(null), 'Air_mean': sample_df.loc[sample_df.condition.eq('Air'), f].mean(), 'Hyperoxia_mean': sample_df.loc[sample_df.condition.eq('Hyperoxia'), f].mean()})
    out = pd.DataFrame(rows)
    out['FDR'] = bh(out['exact_p'])
    return out

def analyze_mouse():
    a = ad.read_h5ad(MOUSE_H5AD)
    keep = a.obs['sample_id'].astype(str).ne('gxz12').to_numpy()
    a = a[keep].copy()
    obs = a.obs.copy().reset_index(drop=False).rename(columns={'index': 'cell_id'})
    obs['sample_id'] = obs['sample_id'].astype(str)
    all_candidates = list(dict.fromkeys(cs['mouse_symbol'].tolist() + ct['mouse_symbol'].tolist() + mechanism_mouse + extended_mouse_program_genes))
    expr = extract_log(a, all_candidates)
    expr.index = obs.index
    modules = {'Cross_species_concordance': list(cs.loc[cs.direction.eq('increased'), 'mouse_symbol']) + ['-' + x for x in cs.loc[cs.direction.eq('decreased'), 'mouse_symbol']], 'Cross_tissue_concordance': list(ct.loc[ct.consensus_direction.eq('increased'), 'mouse_symbol']) + ['-' + x for x in ct.loc[ct.consensus_direction.eq('decreased'), 'mouse_symbol']], 'Iron_uptake_storage': ['Trf', 'Tfrc', 'Steap3', 'Slc11a2', 'Fth1', 'Ftl1', 'Ncoa4', 'Slc40a1'], 'Ferroptosis_pressure': ['Hmox1', 'Acsl4', 'Alox15', 'Ptgs2', 'Ncoa4', 'Tfrc'], 'NRF2_antioxidant_defense': ['Nqo1', 'Gsta1', 'Sod1', 'Sod2', 'Cat', 'Hmox1'], 'Vascular_integrity': ['Flt1', 'Kdr', 'Nrp1', 'Nrp2', 'Emcn', 'Pecam1', 'Klf2'], 'ECM_remodeling': ['Col1a1', 'Col3a1', 'Fn1', 'Sparc', 'Thbs1', 'Tgfb1']}
    direction_modules = {}
    for name, genes in modules.items():
        direction_modules[name] = [g.lstrip('-') for g in genes]
    scores, cov = add_z_modules(expr, direction_modules)
    for name, genes in modules.items():
        neg = [g[1:] for g in genes if g.startswith('-') and g[1:] in expr]
        pos = [g for g in genes if not g.startswith('-') and g in expr]
        if neg:
            zpos = ((expr[pos] - expr[pos].mean()) / expr[pos].std().replace(0, np.nan)).mean(axis=1) if pos else 0
            zneg = ((expr[neg] - expr[neg].mean()) / expr[neg].std().replace(0, np.nan)).mean(axis=1)
            scores[name] = pd.Series(zpos, index=expr.index).fillna(0) - zneg.fillna(0)
    cov['species'] = 'mouse'
    cov.to_csv(TAB / 'mouse_spatial_module_gene_coverage.csv', index=False)
    catalog = pd.DataFrame({'gene': all_candidates})
    catalog['measured_mouse_Xenium'] = catalog.gene.isin(a.var_names)
    catalog.to_csv(TAB / 'mouse_spatial_candidate_gene_coverage.csv', index=False)
    mean_summary(obs, expr, ['condition', 'deconv_celltype']).to_csv(TAB / 'mouse_candidate_expression_by_condition_celltype.csv', index=False)
    mean_summary(obs, expr, ['condition', 'niche']).to_csv(TAB / 'mouse_candidate_expression_by_condition_niche.csv', index=False)
    mean_summary(obs, expr, ['condition', 'stress_zone']).to_csv(TAB / 'mouse_candidate_expression_by_condition_stress_zone.csv', index=False)
    mean_summary(obs, scores, ['condition', 'deconv_celltype']).to_csv(TAB / 'mouse_modules_by_condition_celltype.csv', index=False)
    mean_summary(obs, scores, ['condition', 'niche']).to_csv(TAB / 'mouse_modules_by_condition_niche.csv', index=False)
    mean_summary(obs, scores, ['condition', 'stress_zone']).to_csv(TAB / 'mouse_modules_by_condition_stress_zone.csv', index=False)
    sample = pd.concat([obs[['sample_id', 'condition', 'sex', 'group']], scores], axis=1).groupby('sample_id', observed=True).agg({'condition': 'first', 'sex': 'first', 'group': 'first', **{c: 'mean' for c in scores.columns}})
    sample.to_csv(TAB / 'mouse_module_scores_by_sample_no_gxz12.csv')
    stat = exact_sex_stratified(sample, list(scores.columns))
    stat.to_csv(TAB / 'mouse_module_exact_statistics_no_gxz12.csv', index=False)
    sample_order = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gcz13', 'gcz14', 'gcz15']
    for name, cmap in [('Cross_species_concordance', 'coolwarm'), ('Cross_tissue_concordance', 'coolwarm'), ('Iron_uptake_storage', 'magma'), ('Ferroptosis_pressure', 'inferno'), ('NRF2_antioxidant_defense', 'viridis'), ('Vascular_integrity', 'cividis'), ('ECM_remodeling', 'rocket')]:
        spatial_grid(obs, scores[name], 'sample_id', sample_order, f"{name.replace('_', ' ')} across 11 mouse lung sections (gxz12 excluded)", FM, f'A_spatial_{name}_all_11_samples', cmap=cmap)
    key = [g for g in ['Trf', 'Tfrc', 'Fth1', 'Hmox1', 'Acsl4', 'Gsr', 'Gclm', 'Srxn1', 'Prdx6', 'Flt1', 'Nrp2', 'Icam1', 'Col1a1'] if g in expr]
    matched_gene_grid(obs, expr, 'sample_id', ['kxz1', 'gxz10', 'kcz2', 'gcz13'], key[:10], 'Cell-resolved candidate genes in sex-matched Air and hyperoxia sections', FM, 'B_key_candidate_gene_maps_matched_sections')
    ct_sum = pd.read_csv(TAB / 'mouse_candidate_expression_by_condition_celltype.csv')
    ct_sum['column'] = ct_sum['condition'].astype(str) + ' | ' + ct_sum['deconv_celltype'].astype(str)
    priority_mouse = [human_to_mouse(g) for g in priority.gene.astype(str)] + mechanism_mouse
    ct_sum = ct_sum[ct_sum.feature.isin(priority_mouse)]
    heatmap(ct_sum, 'feature', 'column', 'mean_log_expression', 'C  Candidate expression by condition and assigned cell type', FM, 'C_candidate_expression_celltype_heatmap', figsize=(15, 10), center=None, cmap='mako')
    ni_sum = pd.read_csv(TAB / 'mouse_candidate_expression_by_condition_niche.csv')
    ni_sum['column'] = ni_sum['condition'].astype(str) + ' | ' + ni_sum['niche'].astype(str)
    ni_sum = ni_sum[ni_sum.feature.isin(priority_mouse)]
    heatmap(ni_sum, 'feature', 'column', 'mean_log_expression', 'D  Candidate expression by global niche', FM, 'D_candidate_expression_niche_heatmap', figsize=(14, 9), center=None, cmap='rocket')
    long = sample.reset_index().melt(['sample_id', 'condition', 'sex', 'group'], var_name='module', value_name='score')
    fig, ax = plt.subplots(figsize=(10.5, 5.4))
    sns.boxplot(data=long, x='module', y='score', hue='condition', palette={'Air': '#2474B5', 'Hyperoxia': '#D84A3A'}, fliersize=0, linewidth=0.8, width=0.62, ax=ax)
    sns.stripplot(data=long, x='module', y='score', hue='condition', dodge=True, palette={'Air': '#2474B5', 'Hyperoxia': '#D84A3A'}, edgecolor='white', linewidth=0.5, size=5.2, ax=ax)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[:2], labels[:2], title='Exposure', frameon=False)
    ax.set_title('E  Spatial candidate programs by biological sample (gxz12 excluded)', loc='left', fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('Mean standardized score')
    ax.tick_params(axis='x', rotation=35)
    sns.despine(ax=ax)
    save(fig, FM, 'E_sample_level_module_distributions_no_gxz12')
    zone_sum = pd.read_csv(TAB / 'mouse_modules_by_condition_stress_zone.csv')
    zone_sum['column'] = zone_sum.condition.astype(str) + ' | ' + zone_sum.stress_zone.astype(str)
    heatmap(zone_sum, 'feature', 'column', 'mean_log_expression', 'F  Candidate programs across hypoxia/oxidative-stress zones', FM, 'F_module_by_stress_zone_heatmap', figsize=(9.8, 4.5), center=0, cmap='vlag')
    return {'n_cells': int(a.n_obs), 'n_genes': int(a.n_vars), 'n_samples': int(obs.sample_id.nunique()), 'candidate_genes_measured': int(expr.shape[1]), 'modules': cov.to_dict('records')}

def analyze_human():
    a = ad.read_h5ad(HUMAN_H5AD)
    obs = a.obs.copy().reset_index(drop=False).rename(columns={'index': 'cell_id'})
    all_candidates = list(dict.fromkeys(cs.gene.astype(str).tolist() + ct.gene.astype(str).tolist() + mechanism_human + extended_human_program_genes))
    expr = extract_log(a, all_candidates)
    expr.index = obs.index
    modules = {'Cross_species_concordance': list(cs.loc[cs.direction.eq('increased'), 'gene']) + list(cs.loc[cs.direction.eq('decreased'), 'gene']), 'Iron_ferroptosis': ['TF', 'TFRC', 'STEAP3', 'SLC11A2', 'FTH1', 'FTL', 'NCOA4', 'SLC40A1', 'HMOX1', 'ACSL4'], 'GSH_GPX4_defense': ['SLC7A11', 'GPX4', 'GCLC', 'GCLM', 'GSR', 'SRXN1', 'PRDX6'], 'Vascular_integrity': ['FLT1', 'KDR', 'NRP1', 'NRP2', 'EMCN', 'PECAM1', 'KLF2'], 'ECM_inflammation': ['ICAM1', 'SDC4', 'COL1A1', 'COL3A1', 'FN1', 'SPARC', 'THBS1', 'TGFB1']}
    scores, cov = add_z_modules(expr, modules)
    up = [g for g in cs.loc[cs.direction.eq('increased'), 'gene'] if g in expr]
    down = [g for g in cs.loc[cs.direction.eq('decreased'), 'gene'] if g in expr]

    def zmean(gs):
        if not gs:
            return pd.Series(0, index=expr.index)
        z = (expr[gs] - expr[gs].mean()) / expr[gs].std().replace(0, np.nan)
        return z.mean(axis=1).fillna(0)
    scores['Cross_species_concordance'] = zmean(up) - zmean(down)
    cov['species'] = 'human'
    cov.to_csv(TAB / 'human_spatial_module_gene_coverage.csv', index=False)
    pd.DataFrame({'gene': all_candidates, 'measured_human_Xenium': [g in a.var_names for g in all_candidates]}).to_csv(TAB / 'human_spatial_candidate_gene_coverage.csv', index=False)
    for by, fn in [(['diagnosis', 'deconv_celltype'], 'human_candidate_expression_by_diagnosis_celltype.csv'), (['diagnosis', 'niche'], 'human_candidate_expression_by_diagnosis_niche.csv'), (['diagnosis', 'stress_zone'], 'human_candidate_expression_by_diagnosis_stress_zone.csv')]:
        mean_summary(obs, expr, by).to_csv(TAB / fn, index=False)
    mean_summary(obs, scores, ['diagnosis', 'deconv_celltype']).to_csv(TAB / 'human_modules_by_diagnosis_celltype.csv', index=False)
    mean_summary(obs, scores, ['diagnosis', 'niche']).to_csv(TAB / 'human_modules_by_diagnosis_niche.csv', index=False)
    section_order = list(dict.fromkeys(obs['section'].astype(str).tolist()))
    for name, cmap in [('Cross_species_concordance', 'coolwarm'), ('Iron_ferroptosis', 'magma'), ('GSH_GPX4_defense', 'viridis'), ('ECM_inflammation', 'rocket')]:
        spatial_grid(obs, scores[name], 'section', section_order, f"{name.replace('_', ' ')} across human BPD Xenium sections", FH, f'A_human_spatial_{name}_all_sections', cmap=cmap, ncol=3, s=0.16)
    key = [g for g in ['GSR', 'GCLM', 'HMOX1', 'SLC7A11', 'ICAM1', 'COL1A1'] if g in expr]
    matched_gene_grid(obs, expr, 'section', section_order, key, 'Directly measured redox, adhesion and matrix candidates in human BPD', FH, 'B_human_key_candidate_gene_maps')
    ct_sum = pd.read_csv(TAB / 'human_candidate_expression_by_diagnosis_celltype.csv')
    ct_sum['column'] = ct_sum.diagnosis.astype(str) + ' | ' + ct_sum.deconv_celltype.astype(str)
    pgenes = list(priority.gene.astype(str)) + mechanism_human
    ct_sum = ct_sum[ct_sum.feature.isin(pgenes)]
    heatmap(ct_sum, 'feature', 'column', 'mean_log_expression', 'C  Human BPD candidate expression by diagnosis and cell type', FH, 'C_human_candidate_celltype_heatmap', figsize=(15, 8.5), center=None, cmap='mako')
    ni_sum = pd.read_csv(TAB / 'human_candidate_expression_by_diagnosis_niche.csv')
    ni_sum['column'] = ni_sum.diagnosis.astype(str) + ' | ' + ni_sum.niche.astype(str)
    ni_sum = ni_sum[ni_sum.feature.isin(pgenes)]
    heatmap(ni_sum, 'feature', 'column', 'mean_log_expression', 'D  Human BPD candidate expression by global niche', FH, 'D_human_candidate_niche_heatmap', figsize=(15, 8.5), center=None, cmap='rocket')
    return {'n_cells': int(a.n_obs), 'n_genes': int(a.n_vars), 'n_sections': int(obs.section.nunique()), 'candidate_genes_measured': int(expr.shape[1]), 'modules': cov.to_dict('records')}
if __name__ == '__main__':
    summary = {'mouse': analyze_mouse(), 'human': analyze_human(), 'important_interpretation': 'TF/TFRC are not measured in the 343-gene human Xenium panel; human support is downstream-module evidence only.'}
    (ROOT / 'spatial_candidate_analysis_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(summary, ensure_ascii=False, indent=2))
