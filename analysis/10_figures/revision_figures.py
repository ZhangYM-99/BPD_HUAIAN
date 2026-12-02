# Analysis: 10_figures
# Purpose: Final panel plotting and portrait assembly; entry point: polish_figure_layout.py.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Colour is based on global sorted zone order, not sample-specific order.
    # Fixed physical width, variable row heights; no aspect distortion, no caption headers.

"""Replot source data without embedded panel headings; assemble vector portrait figures."""
from pathlib import Path
import sys, json, csv, shutil, string, math, functools, re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
import seaborn as sns
import fitz
from PIL import Image
import build_submission_figures as old
ROOT = old.TASK
WORK = ROOT / 'work/revision_20261104'
OUT = ROOT / 'outputs/BPD_submission_revision_20261105'
PAN = OUT / 'individual_panels'
SRC = OUT / 'source_data'
for p in [PAN, SRC, OUT / 'main_figures', OUT / 'supplementary_figures', OUT / 'preview']:
    p.mkdir(parents=True, exist_ok=True)
PRIOR = old.PRIOR
CAND = old.CAND / 'tables'
CROSS = old.CROSS / 'tables'
RUN = Path('data/local_user/Documents/Codex/2026-10-06/qin/outputs/01a10ee6-0a89-74f3-813d-ac4f64572bcf')
SC = RUN / 'BPD_advanced_P14_public_huaian'
FINE = RUN / 'BPD_fine_fibroblast_validation'
ANN = RUN / 'BPD_annotation_refined_v3'
CT = old.SCISSOR / 'comparison/tables'
FULL = old.SCISSOR / 'full/results/Scissor_multicohort_full_cell_assignments.csv.gz'
EPI = old.SCISSOR / 'epithelial/results/Scissor_multicohort_epithelial_cell_assignments.csv.gz'
SP = WORK / 'mouse_spatial/retested_tables'
MD = old.VS / 'md/analysis_100ns'
COLORS = ['#3C5488', '#E64B35', '#00A087', '#4DBBD5', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85', '#8C6BB1', '#E5A000', '#2E8B57', '#D95F9A', '#4575B4', '#A6CEE3', '#FB9A99', '#CAB2D6', '#6A3D9A', '#B2DF8A']
GROUP = {'Normoxia': COLORS[0], 'Air': COLORS[0], 'Hyperoxia': COLORS[1], 'Control': COLORS[0], 'BPD': COLORS[1]}
mpl.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'axes.labelsize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 8.5, 'axes.titlesize': 10, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.65, 'savefig.facecolor': 'white'})
USED = {}
MAN = []

@functools.lru_cache(maxsize=100)
def read(p):
    p = Path(p)
    df = pd.read_csv(p)
    key = str(p)
    if key not in USED:
        name = f'{len(USED) + 1:03d}_{p.name}'
        shutil.copy2(p, SRC / name)
        USED[key] = name
    return df

def short(x):
    s = str(x).replace('_', ' ').replace('Homeostatic/mature AT2', 'Mature AT2').replace('Primed/stressed AT2', 'Primed AT2').replace('Inflammatory/injury AT2', 'Inflammatory AT2').replace('Contractile/homeostatic myofibroblast', 'Contractile myofib.').replace('Cycling fibroblast/myofibroblast', 'Cycling fibroblast').replace('SPP1+ recruited/interstitial macrophage', 'SPP1+ macrophage').replace('Alveolar Macrophages', 'Alveolar macrophage').replace('Matrix/adventitial fibroblast', 'Matrix fibroblast').replace('Activated alveolar fibroblast', 'Activated fibroblast')
    return '\n'.join(__import__('textwrap').wrap(s, 24))

def heat(ax, mat, label='Effect', center=0, cmap='RdBu_r'):
    mat = mat.apply(pd.to_numeric, errors='coerce')
    sns.heatmap(mat, ax=ax, cmap=cmap, center=center, cbar_kws={'label': label, 'shrink': 0.65, 'pad': 0.03}, linewidths=0.2, linecolor='white')
    ax.set(xlabel='', ylabel='')
    ax.set_yticks(np.arange(len(mat)) + 0.5, [short(x) for x in mat.index], rotation=0)
    ax.set_xticks(np.arange(len(mat.columns)) + 0.5, [short(x) for x in mat.columns], rotation=45, ha='right')

def wide_heat(ax, path, n=16, label='Score', center=0):
    z = read(path).set_index(read(path).columns[0])
    z = z.select_dtypes('number')
    if len(z) > n:
        z = z.loc[z.abs().max(axis=1).nlargest(n).index]
    heat(ax, z, label, center)

def effect(ax, path, name, effect, fdr=None, n=16, filter_col=None, filter_val=None):
    z = read(path).copy()
    if filter_col:
        z = z[z[filter_col] == filter_val]
    z = z.loc[z[effect].abs().nlargest(n).index].sort_values(effect)
    ax.hlines(np.arange(len(z)), 0, z[effect], color='#BEBEBE', lw=2)
    ax.scatter(z[effect], np.arange(len(z)), c=np.where(z[effect] >= 0, COLORS[1], COLORS[0]), s=38, zorder=3)
    ax.set_yticks(np.arange(len(z)), [short(v) for v in z[name]])
    ax.axvline(0, color='#777777', lw=0.6)
    ax.set_xlabel(effect.replace('_', ' '))
    if fdr:
        for i, v in enumerate(z[fdr]):
            if v < 0.05:
                ax.annotate('*', (z[effect].iloc[i], i), xytext=(5, 0), textcoords='offset points', va='center')

def compartment_data(kind, what):
    if kind == 'fibroblast':
        roots = {'roe': FINE / 'tables/public_P14_fine_roe.csv', 'composition': FINE / 'tables/public_sample_subtype_proportions.csv', 'cell': FINE / 'trajectory_fibroblast/tables/public_fine_fibroblast_cell_pseudotime.csv', 'curves': FINE / 'trajectory_fibroblast/tables/public_fine_fibroblast_group_specific_curves.csv', 'shared': FINE / 'trajectory_fibroblast/tables/public_fine_fibroblast_curve_coordinates.csv', 'tf': FINE / 'tf_activity_fibroblast/tables/public_fine_fibroblast_tf_group_comparison.csv', 'pt': FINE / 'trajectory_fibroblast/tables/public_fine_fibroblast_sample_median_pseudotime.csv', 'lr': FINE / 'cellchat_fibroblast/tables/public_fine_fibroblast_differential_interactions.csv'}
    else:
        roots = {'roe': SC / f'roe/tables/public_{kind}_roe.csv', 'composition': SC / f'roe/tables/public_{kind}_sample_composition.csv', 'cell': SC / f'trajectory/tables/public_{kind}_cell_pseudotime.csv', 'curves': SC / f'trajectory/tables/public_{kind}_group_specific_curves.csv', 'shared': SC / f'trajectory/tables/public_{kind}_curve_coordinates.csv', 'tf': SC / f'tf_activity/tables/public_{kind}_tf_group_comparison.csv', 'pt': SC / f'trajectory/tables/public_{kind}_sample_median_pseudotime.csv', 'lr': SC / f'cellchat/public/tables/public_{kind}_differential_interactions.csv'}
    p = roots[what]
    if not p.exists():
        hits = list(old.LEGACY.rglob(p.name))
        if hits:
            p = hits[0]
    return p

def cells(kind):
    exported = WORK / f'{kind}_cells.csv.gz'
    if exported.exists():
        z = read(exported).copy()
        z['subtype'] = z['epithelial_subtype_5class' if kind == 'epithelial' else 'myeloid_subtype_v2']
        return z
    p = compartment_data(kind, 'cell')
    if p.exists():
        return read(p).copy()
    z = read(EPI if kind == 'epithelial' else FULL).copy()
    if kind == 'myeloid':
        raise RuntimeError('Refined myeloid coordinate export required')
    return z

def umap(ax, kind='epithelial', column=None, trajectory=None):
    z = cells(kind)
    xs = [c for c in z if c.lower() in ['umap_1', 'umap1']][0]
    ys = [c for c in z if c.lower() in ['umap_2', 'umap2']][0]
    col = column or ('subtype' if 'subtype' in z else 'primary_label')
    if col not in z:
        col = next((c for c in ['fine_label', 'celltype', 'cell_type', 'primary', 'annotation_primary', 'original_celltype'] if c in z))
    for i, (name, g) in enumerate(z.groupby(col, observed=True)):
        ax.scatter(g[xs], g[ys], s=2.6, alpha=0.65, color=GROUP.get(str(name), COLORS[i % len(COLORS)]), label=short(name), rasterized=True, linewidths=0)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.08), ncol=2, markerscale=3, frameon=False, handletextpad=0.2, columnspacing=0.9)
    if trajectory:
        c = read(compartment_data(kind, trajectory))
        group = ['group', 'lineage'] if 'group' in c else ['lineage']
        for k, g in c.groupby(group, sort=False):
            ax.plot(g.x, g.y, lw=1.5, c=GROUP.get(k[0], '#252525'))
    ax.set(xlabel='UMAP 1', ylabel='UMAP 2')
    ax.set_xticks([])
    ax.set_yticks([])

def roe(ax, kind):
    z = read(compartment_data(kind, 'roe')).set_index('group').T
    heat(ax, np.log2(z.clip(lower=0.001)), 'log2 observed / expected')

def composition(ax, kind):
    z = read(compartment_data(kind, 'composition')).copy()
    ck = next((c for c in ['cell_type', 'subtype', 'fine_subtype'] if c in z))
    vk = next((c for c in ['proportion', 'fraction'] if c in z))
    order = list(z[ck].unique())
    rg = np.random.default_rng(42)
    for j, (grp, g) in enumerate(z.groupby('group')):
        for i, typ in enumerate(order):
            a = g[g[ck] == typ][vk].to_numpy()
            pos = i + (-0.15 if j == 0 else 0.15)
            ax.scatter(a * 100, pos + rg.uniform(-0.05, 0.05, len(a)), s=24, color=GROUP.get(grp, COLORS[j]), alpha=0.8, label=grp if i == 0 else None)
            if len(a):
                ax.plot([np.mean(a) * 100] * 2, [pos - 0.09, pos + 0.09], c='black', lw=1.3)
    ax.set_yticks(range(len(order)), [short(x) for x in order])
    ax.set_xlabel('Cells per sample (%)')
    ax.legend(frameon=False)

def tf(ax, kind, n=14):
    z = read(compartment_data(kind, 'tf'))
    ids = z.groupby('tf').delta.apply(lambda x: x.abs().max()).nlargest(n).index
    heat(ax, z[z.tf.isin(ids)].pivot_table(index='tf', columns='subtype', values='delta'), 'TF activity change')

def pt(ax, kind):
    z = read(compartment_data(kind, 'pt'))
    sns.boxplot(data=z, x='value', y='subtype', hue='group', palette=GROUP, ax=ax, showfliers=False, linewidth=0.7)
    ax.set(xlabel='Sample median pseudotime', ylabel='')
    ax.set_yticklabels([short(t.get_text()) for t in ax.get_yticklabels()])
    ax.legend(frameon=False)

def lr(ax, kind, n=14, network=False, pathway=False):
    z = read(compartment_data(kind, 'lr')).copy()
    if network:
        m = z.pivot_table(index='source', columns='target', values='delta_prob', aggfunc='sum').fillna(0)
        heat(ax, m, 'Change in inferred strength')
        return
    if pathway:
        m = z.groupby('pathway_name')[['prob_Normoxia', 'prob_Hyperoxia']].sum()
        m = m.loc[m.max(axis=1).nlargest(n).index].sort_values('prob_Hyperoxia')
        yy = np.arange(len(m))
        ax.hlines(yy, m.prob_Normoxia, m.prob_Hyperoxia, color='#BBBBBB')
        for col, c, label in [('prob_Normoxia', COLORS[0], 'Normoxia'), ('prob_Hyperoxia', COLORS[1], 'Hyperoxia')]:
            ax.scatter(m[col], yy, c=c, s=30, label=label)
        ax.set_yticks(yy, m.index)
        ax.set_xlabel('Inferred pathway strength')
        ax.legend(frameon=False)
        return
    z = z.loc[z.delta_prob.abs().nlargest(n).index].copy()
    z['pair'] = z.ligand + '–' + z.receptor
    z['edge'] = z.source + ' → ' + z.target
    z = z.drop_duplicates(['pair', 'edge'])
    pairs = list(z.pair.unique())
    edges = list(z.edge.unique())
    vmax = max(z.delta_prob.abs().max(), 1e-08)
    ax.scatter([edges.index(x) for x in z.edge], [pairs.index(x) for x in z.pair], s=30 + 130 * z.delta_prob.abs() / vmax, c=z.delta_prob, cmap='RdBu_r', vmin=-vmax, vmax=vmax, edgecolors='white', lw=0.3)
    ax.set_xticks(range(len(edges)), [short(x) for x in edges], rotation=50, ha='right')
    ax.set_yticks(range(len(pairs)), pairs)
    ax.figure.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-vmax, vmax), cmap='RdBu_r'), ax=ax, shrink=0.55, label='Change in probability', pad=0.03)

def cross(ax):
    z = read(CROSS / 'cross_species_same_direction_candidates_updated.csv').head(14).sort_values('mean_logFC_mouse')
    yy = np.arange(len(z))
    ax.hlines(yy, z.mean_logFC_human, z.mean_logFC_mouse, color='#BBBBBB')
    ax.scatter(z.mean_logFC_human, yy, c=COLORS[0], s=35, label='Human blood')
    ax.scatter(z.mean_logFC_mouse, yy, c=COLORS[1], s=35, label='Mouse lung')
    ax.set_yticks(yy, z.gene)
    ax.set_xlabel('Mean log2 fold change')
    ax.legend(frameon=False)
    ax.axvline(0, lw=0.6, color='gray')

def candidate_heat(ax, species='human', context='celltype'):
    key = {'celltype': 'deconv_celltype', 'niche': 'niche', 'stress_zone': 'stress_zone'}[context]
    p = CAND / f"{species}_candidate_expression_by_{('diagnosis' if species == 'human' else 'condition')}_{context}.csv"
    z = read(p)
    m = z.pivot_table(index='feature', columns=key, values='mean_log_expression')
    genes = [g for g in ['GDF15', 'GSR', 'GCLM', 'FTH1', 'ICAM1', 'COL1A1', 'SPARC', 'HMOX1', 'GPX4', 'Gdf15', 'Gsr', 'Gclm', 'Fth1', 'Icam1', 'Col1a1', 'Sparc', 'Hmox1', 'Gpx4'] if g in m.index]
    m = m.loc[genes] if genes else m.head(12)
    heat(ax, m, 'Mean log expression', None, 'YlGnBu')

def scrna_heat(ax):
    z = read(CAND / 'scRNA_candidate_pseudobulk_DE_by_celltype.csv')
    genes = ['Gdf15', 'Srxn1', 'Prdx6', 'Gsr', 'Gclm', 'Tmbim1', 'Fth1', 'Icam1', 'Trf', 'Tfrc']
    heat(ax, z[z.gene.isin(genes)].pivot_table(index='gene', columns='celltype', values='logFC'), 'Pseudobulk log2 FC')

def dot(ax):
    z = read(CAND / 'scRNA_candidate_expression_by_celltype_condition.csv')
    z = z[z.gene.isin(['Gdf15', 'Fth1', 'Icam1', 'Trf', 'Tfrc', 'Gsr', 'Gclm'])]
    z = z.groupby(['celltype', 'gene'], as_index=False).agg({'mean_log_expression': 'mean', 'detection_fraction': 'mean'})
    x = list(z.gene.unique())
    y = list(z.celltype.unique())
    sc = ax.scatter([x.index(a) for a in z.gene], [y.index(a) for a in z.celltype], s=10 + 100 * z.detection_fraction, c=z.mean_log_expression, cmap='viridis', edgecolor='white', lw=0.3)
    ax.set_xticks(range(len(x)), x, rotation=45, ha='right')
    ax.set_yticks(range(len(y)), [short(a) for a in y])
    ax.figure.colorbar(sc, ax=ax, shrink=0.6, label='Mean log expression')

def coverage(ax):
    z = read(CAND / 'human_spatial_candidate_gene_coverage.csv').set_index('gene')
    genes = ['GDF15', 'SRXN1', 'PRDX6', 'GSR', 'GCLM', 'TMBIM1', 'FTH1', 'ICAM1', 'TF', 'TFRC']
    m = z.reindex(genes).fillna(False).astype(bool).astype(int)
    sns.heatmap(m, ax=ax, cmap=mpl.colors.ListedColormap(['#EEEEEE', COLORS[2]]), vmin=0, vmax=1, cbar=False, annot=m.map(lambda x: 'Measured' if x else 'Not in panel'), fmt='', linewidths=1)
    ax.set_xticklabels(['Human Xenium'])
    ax.set(xlabel='', ylabel='')
    ax.tick_params(axis='y', rotation=0)

def priority(ax):
    effect(ax, CAND / 'integrated_candidate_prioritization.csv', 'gene', 'evidence_score', n=12)

def ko(ax):
    effect(ax, CAND / 'virtual_perturbation_disease_alignment.csv', 'target', 'KO_vs_hyperoxia_spearman', 'FDR', n=14)

def shifts(ax, oe=False):
    z = read(CAND / 'virtual_perturbation_program_shifts.csv')
    z = z.copy()
    z['target_cell'] = z.target + ' / ' + z.celltype
    heat(ax, z.pivot_table(index='target_cell', columns='program', values='linearized_OE_shift' if oe else 'KO_shift'), 'Predicted program shift')

@functools.lru_cache(maxsize=2)
def spatial(species):
    p = WORK / f'{species}_spatial_obs.csv.gz'
    z = read(p).copy()
    ann = read(WORK / f'{species}_spatial/tables/cell_zone_annotations.csv.gz')
    key = 'sample_id' if species == 'mouse' else 'sample_section'
    z = z.merge(ann, on=['cell_id', key], how='left', validate='one_to_one')
    return z

def spatial_map(ax, species, sample):
    z = spatial(species)
    key = 'sample_id' if species == 'mouse' else 'sample_section'
    g = z[z[key] == sample]
    if g.empty:
        raise ValueError(sample)
    g = g.copy()
    if species == 'mouse':
        g['spatial_x'], g['spatial_y'] = (g.spatial_y.to_numpy(), -g.spatial_x.to_numpy())
    for i, (name, q) in enumerate(g.groupby('full_coverage_zone')):
        ax.scatter(q.spatial_x, q.spatial_y, s=1.4, c=COLORS[i % len(COLORS)], rasterized=True, linewidths=0)
    ax.clear()
    cats = sorted(z.full_coverage_zone.dropna().unique())
    for i, name in enumerate(cats):
        q = g[g.full_coverage_zone == name]
        ax.scatter(q.spatial_x, q.spatial_y, s=1.5, c=COLORS[i], rasterized=True, linewidths=0)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.axis('off')
    xmin, xmax = (g.spatial_x.min(), g.spatial_x.max())
    ymin, ymax = (g.spatial_y.min(), g.spatial_y.max())
    bar = 500 if xmax - xmin > 2000 else 200
    ax.plot([xmin, xmin + bar], [ymax, ymax], c='black', lw=2)
    ax.text(xmin + bar / 2, ymax - (ymax - ymin) * 0.035, f'{bar} µm', ha='center', fontsize=9)
    ax.text(0.01, 1.04, str(sample), transform=ax.transAxes, ha='left', va='bottom', fontsize=10)

def spatial_profile(ax, species='human', cell=False):
    p = WORK / f"{species}_spatial/tables/zone_{('celltype' if cell else 'program')}_profiles.csv"
    z = read(p).set_index(read(p).columns[0])
    z.index = [str(x).split('_')[0] for x in z.index]
    z = z.T
    if len(z) > 14:
        z = z.loc[z.var(axis=1).nlargest(14).index]
    heat(ax, z, 'Mean profile', 0 if not cell else None, 'RdBu_r' if not cell else 'YlGnBu')

def spatial_composition(ax, species='human', niche=False):
    if niche:
        p = SP / 'niche_sample_proportions_no_gxz12.csv'
        key = 'sample_id'
        category = 'niche'
    else:
        p = WORK / f"{species}_spatial/tables/{('section' if species == 'human' else 'sample')}_zone_proportions.csv"
        key = 'sample_section' if species == 'human' else 'sample_id'
        category = 'zone'
    z = read(p)
    m = z.pivot_table(index=key, columns=category, values='fraction').fillna(0)
    if 'gxz12' in m.index:
        m = m.drop('gxz12')
    m.columns = [str(x).split('_')[0] for x in m.columns]
    m.plot.bar(stacked=True, color=COLORS[:len(m.columns)], ax=ax, width=0.9)
    ax.set(ylabel='Cell fraction', xlabel='')
    ax.set_xticklabels(m.index, rotation=45, ha='right')
    ax.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.53), handlelength=1, columnspacing=0.7)

def mcn(ax, target='AT2'):
    z = read(SP / f'{target}_MCN_burden_no_gxz12.csv')
    sns.boxplot(data=z, x='high_fraction', y='component', hue='condition', palette=GROUP, ax=ax, showfliers=False, linewidth=0.7)
    sns.stripplot(data=z, x='high_fraction', y='component', hue='condition', palette=GROUP, ax=ax, dodge=True, size=4, legend=False)
    ax.set(xlabel='High component score fraction', ylabel=target.replace('_', ' '))
    ax.legend(frameon=False)

def mcn_effect(ax):
    z = read(SP / 'all_MCN_statistics_no_gxz12.csv').copy()
    z = z[z.metric == 'high_fraction']
    z['name'] = z.target_short + ' / ' + z.component
    z = z.loc[z.Hyperoxia_minus_Air.abs().nlargest(14).index].sort_values('Hyperoxia_minus_Air')
    ax.barh(z.name, z.Hyperoxia_minus_Air * 100, color=[COLORS[1] if x > 0 else COLORS[0] for x in z.Hyperoxia_minus_Air])
    ax.set_xlabel('High-score fraction change (pp)')
    ax.axvline(0, c='gray', lw=0.6)

def model(ax):
    ax.axis('off')
    labels = ['Multicohort injury phenotype', 'Stress-primed AT2 and macrophage states', 'Global niche\nCellular composition', 'Spatial programs\nLocal function', 'Target-cell MCNs\nNeighbour context', 'Cross-platform candidate genes', 'Localization and perturbation tests']
    positions = [(0.5, 0.94), (0.5, 0.78), (0.18, 0.54), (0.5, 0.54), (0.82, 0.54), (0.5, 0.29), (0.5, 0.1)]
    for i, (lab, (x, y)) in enumerate(zip(labels, positions)):
        ax.text(x, y, lab, ha='center', va='center', fontsize=10, color='#222222', bbox=dict(boxstyle='round,pad=.45', fc=COLORS[i] + '25', ec=COLORS[i], lw=1))
    for a, b in [(0, 1), (1, 2), (1, 3), (1, 4), (2, 5), (3, 5), (4, 5), (5, 6)]:
        x, y = positions[a]
        xx, yy = positions[b]
        ax.annotate('', xy=(xx, yy + 0.06), xytext=(x, y - 0.06), arrowprops=dict(arrowstyle='->', color='#666666', lw=0.9))

def workflow(ax):
    ax.axis('off')
    labels = ['6 studies · 8 contrasts\n94 bulk RNA samples', 'P14 atlas · 72,109 cells\nEpithelium · 14,752 cells', 'Mouse Xenium · 12 sections\nHuman BPD · 3 donors / 6 sections', 'Cell states and spatial context\nCross-platform candidate prioritization']
    for i, label in enumerate(labels):
        y = 0.88 - i * 0.24
        ax.text(0.5, y, label, ha='center', va='center', fontsize=12, bbox=dict(boxstyle='round,pad=.5', fc=COLORS[i] + '20', ec=COLORS[i]))
        if i < 3:
            ax.annotate('', xy=(0.5, y - 0.16), xytext=(0.5, y - 0.08), arrowprops=dict(arrowstyle='->', color='#555555'))

def md_lines(ax, metric):
    for i, system in enumerate(['ICAM1_326782', 'FTH1_26500', 'FTH1_3HAA']):
        z = read(MD / system / 'trajectory_metrics.csv')
        ax.plot(z.time_ns, z[metric], c=COLORS[i], alpha=0.8, lw=0.8, label=system.replace('_', '–').replace('3HAA', '3-HAA ref.'))
    ax.set(xlabel='Time (ns)', ylabel=metric.replace('_', ' '))
    ax.legend(frameon=False, fontsize=8)

def md_other(ax, metric):
    for i, system in enumerate(['ICAM1_326782', 'FTH1_26500', 'FTH1_3HAA']):
        filename, x, y = {'hbonds': ('hbond_protein_ligand_100ns.csv', 'time_ps', 'hbonds'), 'sasa': ('sasa_protein_100ns.csv', 'time_ps', 'sasa_nm2'), 'rmsf': ('protein_ca_rmsf.csv', 'resid', 'rmsf_nm')}[metric]
        z = read(MD / system / filename)
        xx = z[x] / 1000 if x == 'time_ps' else z[x]
        ax.plot(xx, z[y], c=COLORS[i], lw=0.8, alpha=0.75, label=system.replace('_', '–').replace('3HAA', '3-HAA ref.'))
    ax.set(xlabel='Time (ns)' if x == 'time_ps' else 'Simulation residue', ylabel={'hbonds': 'Protein–ligand hydrogen bonds', 'sasa': 'SASA (nm²)', 'rmsf': 'Cα RMSF (nm)'}[metric])
    ax.legend(frameon=False, fontsize=8)

def md_occ(ax):
    rows = []
    for system, offset in [('ICAM1_326782', 0), ('FTH1_26500', 5), ('FTH1_3HAA', 4)]:
        z = read(MD / system / 'hotspot_contacts.csv').groupby('resid').contact.mean() * 100
        rows.extend([(system + ' / ' + str(int(k) + offset), v) for k, v in z.items()])
    ax.barh([x[0].replace('_', '–') for x in rows], [x[1] for x in rows], color=[COLORS[i % 3] for i in range(len(rows))])
    ax.set_xlabel('Contact occupancy (%)')
    ax.set_xlim(0, 100)

def md_space(ax, system, kind):
    z = read(MD / system / 'pca_projection.csv')
    if kind == 'pca':
        s = ax.scatter(z.PC1_nm, z.PC2_nm, c=z.time_ns, cmap='viridis', s=7)
        ax.figure.colorbar(s, ax=ax, shrink=0.65, label='Time (ns)')
    elif kind == 'fel':
        h, x, y = np.histogram2d(z.PC1_nm, z.PC2_nm, bins=24)
        v = np.full(h.shape, np.nan)
        mask = h > 0
        v[mask] = -np.log(h[mask] / h.max())
        s = ax.pcolormesh(x, y, v.T, cmap='magma_r', shading='auto')
        ax.figure.colorbar(s, ax=ax, shrink=0.65, label='Relative −ln(P/Pmax)')
    else:
        m = read(MD / system / 'ca_dccm.csv').iloc[:, 1:]
        s = ax.imshow(m, cmap='RdBu_r', vmin=-1, vmax=1, origin='lower')
        ax.figure.colorbar(s, ax=ax, shrink=0.65, label='Cα correlation')
        ax.set(xlabel='Cα index', ylabel='Cα index')
        return
    ax.set(xlabel='PC1 (nm)', ylabel='PC2 (nm)')

def panel(fn, title, result='', size=(4.4, 3.4)):
    return dict(fn=fn, title=title, result=result, size=size)

def call(fn, *args, **kwargs):
    return functools.partial(fn, *args, **kwargs)

def oldp(fn, title):
    return panel(fn, title)

def caption_default(title):
    return title + '; values are taken from the archived analysis tables. Interpretation is conditional on the sample design and the reported multiple-testing results.'

def render_panel(spec, path):
    fig, ax = plt.subplots(figsize=spec['size'])
    spec['fn'](ax)
    for a in fig.axes:
        a.set_title('')
        for t in a.findobj(mpl.text.Text):
            if t.get_text():
                t.set_fontsize(max(10, t.get_fontsize()))
    fig.tight_layout(pad=0.5)
    fig.savefig(path.with_suffix('.pdf'), bbox_inches='tight', pad_inches=0.045)
    fig.savefig(path.with_suffix('.png'), dpi=400, bbox_inches='tight', pad_inches=0.045)
    plt.close(fig)

def assemble(name, paths, folder):
    width = 612
    margin = 7
    gap = 9
    gutter = 12
    inner = (width - 2 * margin - gap) / 2
    docs = [fitz.open(p.with_suffix('.pdf')) for p in paths]
    rows = []
    for j in range(0, len(paths), 2):
        ds = docs[j:j + 2]
        w = width - 2 * margin if len(ds) == 1 else inner
        heights = [min(340, d[0].rect.height / d[0].rect.width * (w - gutter)) for d in ds]
        rows.append((j, w, heights, max(heights)))
    height = sum((r[3] + 12 for r in rows)) + margin * 2
    dest = fitz.open()
    page = dest.new_page(width=width, height=max(height, width * 1.22))
    y = margin
    for j, w, hs, h in rows:
        for k, hh in enumerate(hs):
            x = margin + k * (inner + gap)
            page.insert_text((x, y + 10), string.ascii_uppercase[j + k], fontsize=12, fontname='hebo')
            page.show_pdf_page(fitz.Rect(x + gutter, y, w + x, y + hh), docs[j + k], 0, keep_proportion=True)
        y += h + 12
    path = folder / f'{name}.pdf'
    dest.save(path, garbage=4, deflate=True)
    pix = page.get_pixmap(dpi=350)
    pix.save(str(folder / f'{name}.png'))
    im = Image.open(folder / f'{name}.png')
    im.save(folder / f'{name}.tiff', compression='tiff_lzw', dpi=(350, 350))
    page.get_pixmap(dpi=105).save(str(OUT / 'preview' / f'{name}.png'))
    for d in docs:
        d.close()
    dest.close()

def figures():
    P = panel
    O = oldp
    figs = []
    figs.append(('main', 'Figure01', [P(workflow, 'Study design'), O(old.panel_manifest, 'Bulk cohort composition'), O(old.panel_pca, 'Bulk expression after cohort adjustment'), O(old.panel_loco, 'Leave one contrast out prediction'), O(old.panel_volcano, 'Multicohort differential expression'), P(cross, 'Cross species effect sizes'), P(coverage, 'Human Xenium gene coverage'), P(model, 'Study logic')]))
    figs.append(('main', 'Figure02', [P(lambda ax: old.panel_umap(ax, FULL), 'Whole atlas Scissor assignments'), P(lambda ax: old.panel_diverging_fraction(ax, CT / 'new_full_complete_status_tables.csv', 'primary'), 'Whole atlas Scissor fractions'), O(old.panel_enrichment, 'Cell type enrichment'), O(old.panel_myeloid, 'Myeloid state selection'), P(lambda ax: old.panel_umap(ax, EPI), 'Epithelial Scissor assignments'), P(lambda ax: old.panel_diverging_fraction(ax, CT / 'new_epithelial_complete_status_tables.csv', 'fine', annotate=True), 'Refined epithelial selection'), P(lambda ax: old.panel_confusion(ax, CT / 'full_vs_epithelial_same_cell_confusion.csv', 'full_status', 'epithelial_status'), 'Same cell agreement'), O(old.panel_huaian_program, 'Huaian program comparison')]))
    for num, kind in [(3, 'epithelial'), (4, 'myeloid'), (5, 'fibroblast')]:
        ps = [P(call(umap, kind=kind), f'{kind} cell states'), P(call(roe, kind=kind), f'{kind} observed expected enrichment'), P(call(composition, kind=kind), f'{kind} sample composition'), P(call(umap, kind=kind, trajectory='curves'), f'{kind} condition specific trajectories'), P(call(pt, kind=kind), f'{kind} sample pseudotime'), P(call(tf, kind=kind), f'{kind} regulatory activity'), P(call(lr, kind=kind, network=True), f'{kind} communication changes'), P(call(lr, kind=kind), f'{kind} ligand receptor changes'), P(call(lr, kind=kind, pathway=True), f'{kind} pathway strengths')]
        ps.append(O(old.panel_myeloid, 'Myeloid Scissor fractions') if kind == 'myeloid' else P(lambda ax, k=kind: old.panel_diverging_fraction(ax, CT / ('new_epithelial_complete_status_tables.csv' if k == 'epithelial' else 'new_full_complete_status_tables.csv'), 'fine' if k == 'epithelial' else 'compartment', annotate=True), 'Scissor state fractions'))
        figs.append(('main', f'Figure{num:02d}', ps))
    figs.append(('main', 'Figure06', [P(call(spatial_map, species='mouse', sample='kxz1'), 'Air section kxz1'), P(call(spatial_map, species='mouse', sample='gxz10'), 'Hyperoxia section gxz10'), P(call(spatial_composition, species='mouse', niche=True), 'Global niche composition without gxz12'), P(lambda ax: wide_heat(ax, PRIOR / 'niche_multizone_local/tables/niche_celltype_composition.csv', 12, 'Cell fraction', None), 'Global niche cell identities'), P(lambda ax: effect(ax, SP / 'niche_statistics_no_gxz12.csv', 'niche', 'Hyperoxia_minus_Air', 'BH_FDR', 12), 'Global niche effects'), P(mcn_effect, 'Target cell MCN effects'), P(call(mcn, target='Alveolar_Macrophages'), 'Alveolar macrophage MCN sample distributions'), P(call(mcn, target='AT2'), 'AT2 MCN sample distributions'), P(lambda ax: effect(ax, SP / 'spatial_program_statistics_no_gxz12.csv', 'program', 'Hyperoxia_minus_Air', 'BH_FDR', 14, 'metric', 'positive_fraction'), 'Spatial program effects'), P(call(spatial_profile, species='mouse'), 'Mouse zone program identities')]))
    hs = sorted(spatial('human').sample_section.unique())
    figs.append(('main', 'Figure07', [P(call(spatial_map, species='human', sample=s), 'Human section ' + s) for s in hs] + [P(call(spatial_profile, species='human'), 'Human zone programs'), P(call(spatial_composition, species='human'), 'Human section zone proportions'), P(call(candidate_heat, species='human'), 'Human measured candidate expression'), P(coverage, 'Human targeted panel coverage')]))
    figs.append(('main', 'Figure08', [P(cross, 'Cross species candidate effects'), P(scrna_heat, 'Cell type pseudobulk candidate effects'), P(dot, 'Candidate expression and detection'), P(call(candidate_heat, species='mouse'), 'Mouse spatial candidate context'), P(call(candidate_heat, species='human', context='niche'), 'Human niche candidate context'), P(ko, 'Virtual perturbation disease alignment'), P(priority, 'Candidate evidence ranking'), P(model, 'Testable multiscale injury model')]))
    figs.append(('supplementary', 'FigureS01', [P(call(umap, kind='epithelial'), 'Epithelial annotation'), P(call(umap, kind='myeloid'), 'Myeloid annotation'), P(call(umap, kind='fibroblast'), 'Fibroblast annotation'), P(dot, 'Candidate expression detection'), P(call(roe, kind='epithelial'), 'Epithelial annotation enrichment'), P(call(roe, kind='myeloid'), 'Myeloid annotation enrichment'), P(call(roe, kind='fibroblast'), 'Fibroblast annotation enrichment'), O(old.panel_scissor_input, 'Input annotation audit')]))
    figs.append(('supplementary', 'FigureS02', [O(f, t) for f, t in [(old.panel_manifest, 'Cohort inventory'), (old.panel_pca, 'Adjusted PCA'), (old.panel_loco, 'Leave one contrast out AUROC'), (old.panel_spearman, 'Cohort effect concordance'), (old.panel_audit, 'GSE228125 label audit'), (old.panel_volcano, 'Differential expression'), (old.panel_scissor_input, 'Scissor inputs'), (old.panel_study_flow, 'Phenotype projection design')]]))
    figs.append(('supplementary', 'FigureS03', figs[1][2][:7] + [O(old.panel_scissor_summary_cards, 'Scissor model size')]))
    figs.append(('supplementary', 'FigureS04', [O(old.panel_old_new, 'Single versus multicohort selection'), P(lambda ax: old.panel_confusion(ax, CT / 'old_GSE97804_vs_new_multicohort_confusion.csv', 'old_status', 'new_status', cmap='Blues'), 'Single versus multicohort assignments'), O(old.panel_kl26, 'KL26 exclusion sensitivity'), O(old.panel_enrichment, 'Multicohort cell type enrichment'), O(old.panel_myeloid, 'Myeloid recovery'), O(old.panel_huaian_program, 'Huaian program direction'), P(coverage, 'Human spatial measurement coverage'), O(old.panel_audit, 'Bulk label audit')]))
    for num, kind in [(5, 'epithelial'), (6, 'myeloid')]:
        figs.append(('supplementary', f'FigureS{num:02d}', [P(call(umap, kind=kind, trajectory='shared'), 'Shared ' + kind + ' trajectories'), P(call(umap, kind=kind, trajectory='curves'), 'Condition specific ' + kind + ' trajectories'), P(call(pt, kind=kind), 'Sample pseudotime'), P(call(composition, kind=kind), 'Sample cell fractions'), P(call(tf, kind=kind, n=20), 'Extended TF changes', size=(4.4, 4.1)), P(call(lr, kind=kind, n=20), 'Extended ligand receptor changes', size=(4.4, 4.1)), P(call(lr, kind=kind, network=True), 'Communication matrix'), P(call(lr, kind=kind, pathway=True, n=20), 'Extended pathway strengths', size=(4.4, 4.1))]))
    figs.append(('supplementary', 'FigureS07', [P(call(lr, kind=k, network=net, pathway=path), 'Communication ' + k + (' matrix' if net else ' pathway' if path else ' interactions')) for k, net, path in [('overall', True, False), ('overall', False, False), ('overall', False, True), ('fibroblast', True, False), ('fibroblast', False, False), ('fibroblast', False, True), ('myeloid', True, False), ('epithelial', True, False)]]))
    ms = [s for s in sorted(spatial('mouse').sample_id.unique()) if s not in ['gxz12', 'kxz1', 'gxz10']]
    figs.append(('supplementary', 'FigureS08', [P(call(spatial_map, species='mouse', sample=s), 'Mouse section ' + s) for s in ms]))
    figs.append(('supplementary', 'FigureS09', [O(old.panel_huaian_program, 'Huaian program scores'), P(call(composition, kind='fibroblast'), 'Public fibroblast proportions'), P(call(tf, kind='fibroblast'), 'Public fibroblast TF effects'), P(lambda ax: wide_heat(ax, next(old.LEGACY.rglob('cross_dataset_pathway_direction_summary.csv')), 18, 'Pathway change'), 'Cross dataset pathway changes'), P(lambda ax: effect(ax, next(old.LEGACY.rglob('cross_dataset_fibroblast_abundance_direction_summary.csv')), 'subtype', 'public_delta_fraction', 'public_FDR', 10), 'Public fibroblast abundance'), O(old.panel_scissor_summary_cards, 'Scissor model comparison'), P(ko, 'Predicted perturbation alignment'), P(model, 'Directional replication framework')]))
    figs.append(('supplementary', 'FigureS10', [P(cross, 'Cross species transcript effects'), P(scrna_heat, 'Candidate single cell effects'), P(dot, 'Candidate expression'), P(call(candidate_heat, species='mouse'), 'Mouse spatial expression'), P(call(candidate_heat, species='human'), 'Human spatial expression'), P(call(candidate_heat, species='human', context='niche'), 'Human niche expression'), P(priority, 'Evidence priority'), P(coverage, 'Human measured genes')]))
    figs.append(('supplementary', 'FigureS11', [P(ko, 'Virtual KO alignment'), P(call(shifts, oe=False), 'Virtual KO program shifts'), P(call(shifts, oe=True), 'Linearized OE program shifts'), P(scrna_heat, 'Observed disease effects'), P(dot, 'Target detection'), P(priority, 'Target evidence ranking'), P(call(candidate_heat, species='mouse', context='niche'), 'Mouse niche expression'), P(model, 'Proposed validation logic')]))
    figs.append(('supplementary', 'FigureS12', [P(call(md_lines, metric=m), t) for m, t in [('backbone_rmsd_nm', 'Protein backbone RMSD'), ('ligand_rmsd_nm', 'Ligand RMSD after protein alignment'), ('minimum_protein_ligand_distance_nm', 'Nearest protein ligand distance'), ('ligand_heavy_atoms_in_contact', 'Protein contacting ligand atoms'), ('protein_rg_nm', 'Protein radius of gyration'), ('key_hotspots_retained', 'Retained predefined hotspots')]] + [P(call(md_other, metric='hbonds'), 'Recalculated hydrogen bonds'), P(call(md_other, metric='sasa'), 'Protein solvent accessible area'), P(call(md_other, metric='rmsf'), 'Residue fluctuations'), P(md_occ, 'Hotspot occupancy in original structure numbering')]))
    figs.append(('supplementary', 'FigureS13', [P(call(md_space, system=s, kind=k), s + ' ' + k) for s in ['ICAM1_326782', 'FTH1_26500', 'FTH1_3HAA'] for k in ['pca', 'fel', 'dccm']]))
    return figs

def main():
    selected = set(sys.argv[1:])
    for group, name, specs in figures():
        assert 8 <= len(specs) <= 10, (name, len(specs))
        if selected and name not in selected:
            continue
        print('Building', name, flush=True)
        dest = PAN / name
        dest.mkdir(exist_ok=True)
        paths = []
        for i, spec in enumerate(specs):
            path = dest / f'{string.ascii_uppercase[i]}'
            render_panel(spec, path)
            paths.append(path)
            MAN.append({'figure': name, 'panel': string.ascii_uppercase[i], 'title': spec['title'], 'description': spec['result'] or caption_default(spec['title']), 'file': str(path.relative_to(OUT)) + '.pdf'})
        assemble(name, paths, OUT / ('main_figures' if group == 'main' else 'supplementary_figures'))
    oldrows = []
    manifest = OUT / 'panel_manifest.json'
    if selected and manifest.exists():
        oldrows = [r for r in json.loads(manifest.read_text('utf-8')) if r['figure'] not in selected]
    manifest.write_text(json.dumps(oldrows + MAN, ensure_ascii=False, indent=2), encoding='utf-8')
    (OUT / 'source_manifest.json').write_text(json.dumps(USED, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Completed', len(MAN), 'panels', flush=True)
if __name__ == '__main__':
    main()
