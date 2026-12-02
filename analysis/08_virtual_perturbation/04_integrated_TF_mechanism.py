# Analysis: 08_virtual_perturbation
# Purpose: 04 integrated TF mechanism
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
# A. TF evidence chain across compartments
# B. Cell source / receptor landscape
# C. Mechanism diagram
# D. Trf KO/OE program predictions
# E. Candidate prioritization with experimental anchors
# F. Candidate links to CellChat and spatial programs

from __future__ import annotations
from pathlib import Path
import json
import textwrap
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd
import seaborn as sns
ROOT = Path('data/server/BPD_HUAIAN/candidate_spatial_perturbation_20261019')
TAB = ROOT / 'tables'
INP = ROOT / 'inputs'
FIG = ROOT / 'Figure5_integrated_TF_mechanism'
FIG.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42, 'ps.fonttype': 42})
sns.set_style('white')

def save(fig, stem, dpi=340):
    fig.savefig(FIG / f'{stem}.pdf', bbox_inches='tight', facecolor='white')
    fig.savefig(FIG / f'{stem}.png', dpi=dpi, bbox_inches='tight', facecolor='white')
    plt.close(fig)
ct = pd.read_csv(INP / 'cross_tissue_same_direction_candidates.csv')
tf = ct.loc[ct.gene.eq('TF')].iloc[0]
compartments = [x.strip() for x in tf.compartments.split(';')]
fig, ax = plt.subplots(figsize=(8.6, 2.7))
ax.set_xlim(-0.4, len(compartments) + 0.4)
ax.set_ylim(-0.8, 1.15)
ax.axis('off')
colors = ['#3B82F6', '#7C3AED', '#D97706']
for i, (comp, c) in enumerate(zip(compartments, colors)):
    ax.add_patch(FancyBboxPatch((i + 0.05, -0.18), 0.9, 0.52, boxstyle='round,pad=0.04,rounding_size=.08', facecolor=c, edgecolor='none', alpha=0.9))
    ax.text(i + 0.5, 0.08, comp.replace(' ', '\n'), ha='center', va='center', color='white', fontweight='bold', fontsize=9)
    if i < len(compartments) - 1:
        ax.add_patch(FancyArrowPatch((i + 0.96, 0.08), (i + 1.04, 0.08), arrowstyle='-|>', mutation_scale=12, color='#475569'))
ax.text(0, 0.82, 'A  Transferrin is concordantly increased in three independent compartments', fontweight='bold', fontsize=12, ha='left')
ax.text(0, 0.57, 'Blood RNA  →  circulating protein  →  established-BPD lung proteome', fontsize=9.5, color='#475569')
ax.text(len(compartments) - 0.02, -0.48, f'Cross-compartment consistency = {tf.consistency:.0%}', ha='right', fontweight='bold', color='#9A3412')
save(fig, 'A_TF_cross_compartment_evidence')
src = pd.read_csv(TAB / 'Trf_Tfrc_axis_celltype_sources.csv')
src = src[src.gene.isin(['Trf', 'Tfrc', 'Fth1', 'Hmox1', 'Gpx4'])]
focus = ['AT1', 'AT2', 'TransitionalAT2', 'Vascular Endothelial', 'Fibroblast', 'Myofibroblast', 'Alveolar Macrophages', 'Mono/Macro']
src = src[src.celltype.isin(focus)].copy()
src['row'] = src.celltype.astype(str) + ' | ' + src.group.astype(str)
src['mean_scaled'] = src.groupby('gene')['mean_log_expression'].transform(lambda x: (x - x.min()) / (x.max() - x.min() + 1e-09))
fig, ax = plt.subplots(figsize=(8.4, 6.6))
sns.scatterplot(data=src, x='gene', y='row', size='detection_fraction', hue='mean_scaled', sizes=(10, 260), palette='mako', edgecolor='#334155', linewidth=0.35, ax=ax)
ax.set_title('B  Cellular source–recipient landscape of the transferrin/iron axis', loc='left', fontweight='bold', fontsize=12)
ax.set_xlabel('')
ax.set_ylabel('')
ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left', frameon=False)
ax.grid(axis='x', color='#E2E8F0', linewidth=0.6)
sns.despine(ax=ax, left=True, bottom=True)
save(fig, 'B_Trf_Tfrc_cell_source_recipient_dotplot')
fig, ax = plt.subplots(figsize=(13.2, 7.2))
ax.set_xlim(0, 13)
ax.set_ylim(0, 7)
ax.axis('off')
nodes = {'TF / holo-TF\nextracellular iron carrier': (1.3, 5.35, '#7C3AED'), 'TFRC endocytosis\nSTEAP3–SLC11A2': (4.0, 5.35, '#2563EB'), 'Labile Fe²⁺ pool': (6.65, 5.35, '#D97706'), 'Fenton chemistry\nlipid peroxidation': (9.25, 5.35, '#DC2626'), 'GSH–GPX4 defense\nGCLM/GSR/SRXN1/PRDX6': (9.25, 2.05, '#059669'), 'FTH1/FTL storage\nSLC40A1 export': (6.65, 2.05, '#0F766E'), 'AT1/AT2 injury\nendothelial impairment': (11.75, 4.25, '#BE123C'), 'Macrophage iron loading\nNF-κB / inflammatory cues': (4.0, 0.55, '#B45309'), 'Fibroblast activation\nCOL1A1/SPARC/ECM niche': (9.25, 0.55, '#7F1D1D')}
box_size = {}
for label, (x, y, c) in nodes.items():
    w = 2.15 if len(label) < 30 else 2.45
    h = 0.75
    box_size[label] = (w, h)
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle='round,pad=.05,rounding_size=.1', facecolor=c, edgecolor='white', linewidth=1.2))
    ax.text(x, y, label, ha='center', va='center', color='white', fontweight='bold', fontsize=8.5)

def edge(a, b, label='', color='#475569', style='solid', rad=0):
    x1, y1, _ = nodes[a]
    x2, y2, _ = nodes[b]
    ar = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=13, linewidth=1.5, color=color, linestyle=style, connectionstyle=f'arc3,rad={rad}', shrinkA=45, shrinkB=45)
    ax.add_patch(ar)
    if label:
        ax.text((x1 + x2) / 2, (y1 + y2) / 2 + 0.16, label, ha='center', va='center', fontsize=7.5, color=color, bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=1))
edge('TF / holo-TF\nextracellular iron carrier', 'TFRC endocytosis\nSTEAP3–SLC11A2', 'receptor-mediated uptake')
edge('TFRC endocytosis\nSTEAP3–SLC11A2', 'Labile Fe²⁺ pool', 'iron release')
edge('Labile Fe²⁺ pool', 'Fenton chemistry\nlipid peroxidation', 'ROS', color='#DC2626')
edge('Fenton chemistry\nlipid peroxidation', 'AT1/AT2 injury\nendothelial impairment', 'ferroptotic stress', color='#DC2626')
edge('GSH–GPX4 defense\nGCLM/GSR/SRXN1/PRDX6', 'Fenton chemistry\nlipid peroxidation', 'suppresses', color='#059669', style='dashed')
edge('FTH1/FTL storage\nSLC40A1 export', 'Labile Fe²⁺ pool', 'buffers', color='#0F766E', style='dashed')
edge('Labile Fe²⁺ pool', 'Macrophage iron loading\nNF-κB / inflammatory cues', 'alveolar sequestration', color='#B45309', rad=0.08)
edge('Macrophage iron loading\nNF-κB / inflammatory cues', 'Fibroblast activation\nCOL1A1/SPARC/ECM niche', 'paracrine remodeling', color='#B45309')
edge('AT1/AT2 injury\nendothelial impairment', 'Fibroblast activation\nCOL1A1/SPARC/ECM niche', 'failed repair', color='#BE123C')
ax.text(0.2, 6.65, 'C  Working model: TF–TFRC links systemic iron transport to spatial ferroptotic injury and repair failure', fontweight='bold', fontsize=13)
ax.text(0.25, 6.22, 'Observed in this project: TF↑ across blood/protein/lung; FTH1↑; redox genes GSR/GCLM/SRXN1/PRDX6↑; FLT1/NRP2↓; ICAM1/COL1A1 spatially mapped.', fontsize=9, color='#334155')
ax.text(0.25, 5.88, 'Solid arrows: established iron biology. Dashed arrows: protective buffering. Cell-state consequences require perturbation validation.', fontsize=8.5, color='#64748B')
save(fig, 'C_TF_TFRC_ferroptosis_BPD_mechanism')
shift = pd.read_csv(TAB / 'virtual_perturbation_program_shifts.csv')
trf_shift = shift[shift.target.eq('Trf')].copy()
if len(trf_shift):
    plot = trf_shift.melt(['target', 'celltype', 'program', 'n_genes'], ['KO_shift', 'linearized_OE_shift'], var_name='perturbation', value_name='shift')
    plot['perturbation'] = plot.perturbation.map({'KO_shift': 'Trf knockout', 'linearized_OE_shift': 'Trf overexpression*'})
    fig, ax = plt.subplots(figsize=(8.4, 5.1))
    sns.barplot(data=plot, y='program', x='shift', hue='perturbation', palette={'Trf knockout': '#2563EB', 'Trf overexpression*': '#DC2626'}, ax=ax)
    ax.axvline(0, color='#64748B', linewidth=0.8)
    ax.set_xlabel('Predicted signed program shift')
    ax.set_ylabel('')
    ax.set_title(f'D  Trf perturbation in {trf_shift.celltype.iloc[0]}', loc='left', fontweight='bold', fontsize=12)
    ax.text(0, -1.05, '*Overexpression is the sign-inverted local linear approximation of the scTenifoldKnk response.', transform=ax.transAxes, fontsize=7.5, color='#64748B')
    ax.legend(frameon=False, title='Perturbation')
    sns.despine(ax=ax)
    save(fig, 'D_Trf_KO_OE_program_predictions')
priority = pd.read_csv(INP / 'priority_candidates_for_validation.csv')
scde = pd.read_csv(TAB / 'scRNA_candidate_pseudobulk_DE_by_celltype.csv')
ms = pd.read_csv(TAB / 'mouse_spatial_candidate_gene_coverage.csv')
hs = pd.read_csv(TAB / 'human_spatial_candidate_gene_coverage.csv')
ko = pd.read_csv(TAB / 'virtual_perturbation_disease_alignment.csv')

def h2m(g):
    m = {'TF': 'Trf', 'FTH1': 'Fth1', 'GSR': 'Gsr', 'GCLM': 'Gclm', 'SRXN1': 'Srxn1', 'PRDX6': 'Prdx6', 'FLT1': 'Flt1', 'NRP2': 'Nrp2', 'APP': 'App', 'ICAM1': 'Icam1', 'SDC4': 'Sdc4', 'COL1A1': 'Col1a1', 'LAMC2': 'Lamc2', 'SPARC': 'Sparc', 'CFH': 'Cfh', 'LGALS3BP': 'Lgals3bp'}
    return m.get(g, g[:1] + g[1:].lower())
priority['mouse_gene'] = priority.gene.map(h2m)
deagg = scde.groupby('gene').agg(max_abs_scRNA_logFC=('logFC', lambda x: np.nanmax(np.abs(x))), min_scRNA_FDR=('adj.P.Val', 'min')).reset_index()
priority = priority.merge(deagg, left_on='mouse_gene', right_on='gene', how='left', suffixes=('', '_de'))
priority = priority.merge(ms.rename(columns={'gene': 'mouse_gene'}), on='mouse_gene', how='left')
priority = priority.merge(hs.rename(columns={'gene': 'gene', 'measured_human_Xenium': 'human_Xenium_measured'})[['gene', 'human_Xenium_measured']], on='gene', how='left')
priority = priority.merge(ko[['target', 'KO_vs_hyperoxia_spearman', 'linearized_OE_rescue_score']], left_on='mouse_gene', right_on='target', how='left')
mouse_spatial = priority.measured_mouse_Xenium.fillna(False).astype(bool).astype(float)
human_spatial = priority.human_Xenium_measured.fillna(False).astype(bool).astype(float)
sc_evidence = ((-np.log10(priority.min_scRNA_FDR.clip(lower=1e-08))).clip(0, 5) / 5).fillna(0)
rescue = priority.linearized_OE_rescue_score.clip(lower=0).fillna(0)
priority['evidence_score'] = priority.priority.eq('Tier 1').astype(float) * 3 + mouse_spatial * 1.3 + human_spatial * 1.3 + sc_evidence + rescue
priority = priority.sort_values('evidence_score', ascending=False)
priority.to_csv(TAB / 'integrated_candidate_prioritization.csv', index=False)
top = priority.head(16).sort_values('evidence_score')
fig, ax = plt.subplots(figsize=(7.8, 6.1))
ax.hlines(top.gene, 0, top.evidence_score, color='#CBD5E1', linewidth=2)
ax.scatter(top.evidence_score, top.gene, c=np.where(top.priority.eq('Tier 1'), '#B2182B', '#2166AC'), s=70, edgecolor='white', linewidth=0.8)
ax.set_xlabel('Integrated evidence score')
ax.set_ylabel('')
ax.set_title('E  Candidates prioritized for experimental validation', loc='left', fontweight='bold', fontsize=12)
for _, r in top.iterrows():
    flags = []
    if r.get('measured_mouse_Xenium', False) == True:
        flags.append('mouse spatial')
    if r.get('human_Xenium_measured', False) == True:
        flags.append('human spatial')
    if pd.notna(r.get('target')):
        flags.append('virtual KO')
    ax.text(r.evidence_score + 0.06, r.gene, ' · '.join(flags), va='center', fontsize=7, color='#64748B')
sns.despine(ax=ax)
save(fig, 'E_integrated_candidate_prioritization')
links_path = INP / 'candidate_links_to_cellchat_and_spatial_programs.csv'
if links_path.exists():
    links = pd.read_csv(links_path)
    links = links[links.gene.isin(priority.gene)].copy()
    rows = []
    for _, r in links.iterrows():
        for p in str(r.get('cellchat_pathway', '')).split(';'):
            if p and p != 'nan':
                rows.append({'gene': r.gene, 'layer': 'CellChat: ' + p, 'value': 1})
        for p in str(r.get('spatial_program', '')).split(';'):
            if p and p != 'nan':
                rows.append({'gene': r.gene, 'layer': 'Spatial: ' + p, 'value': 1})
    if rows:
        l = pd.DataFrame(rows)
        m = l.pivot_table(index='gene', columns='layer', values='value', fill_value=0)
        fig, ax = plt.subplots(figsize=(max(8, 0.55 * m.shape[1]), max(4, 0.38 * m.shape[0])))
        sns.heatmap(m, cmap=sns.color_palette(['#F8FAFC', '#7C3AED'], as_cmap=True), cbar=False, linewidths=0.5, linecolor='white', ax=ax)
        ax.set_title('F  Candidate genes connect spatial programs with CellChat pathways', loc='left', fontweight='bold', fontsize=12)
        ax.set_xlabel('')
        ax.set_ylabel('')
        ax.tick_params(axis='x', rotation=55)
        save(fig, 'F_candidate_CellChat_spatial_program_links')
summary = {'TF_cross_compartments': compartments, 'TF_consensus_direction': tf.consensus_direction, 'TF_consistency': float(tf.consistency), 'interpretation': 'TF is a secreted iron carrier. scTenifoldKnk captures covariance-based intracellular consequences of Trf expression and does not prove a direct transcriptional TF→target relationship.', 'overexpression_caveat': 'Virtual overexpression is a sign-inverted first-order approximation of the knockout response.', 'human_Xenium_caveat': 'TF and TFRC are absent from the 343-gene human Xenium panel; downstream redox/ECM support is directly measured, while TF localization is not.'}
(ROOT / 'integrated_TF_mechanism_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(summary, ensure_ascii=False, indent=2))
