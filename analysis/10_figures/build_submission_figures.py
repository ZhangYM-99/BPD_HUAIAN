# Analysis: 10_figures
# Purpose: Final panel plotting and portrait assembly; entry point: polish_figure_layout.py.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Nature-inspired visual system
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Custom panels
# -----------------------------------------------------------------------------
    # Identify available fraction columns defensively.
        # Known table layout from comparison script.
# -----------------------------------------------------------------------------
# Generic composite helper
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Main figures
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Supplementary figures
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Legends, manifests and source data
# -----------------------------------------------------------------------------

from __future__ import annotations
import csv
import gzip
import math
import shutil
import textwrap
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle
from PIL import Image, ImageChops
TASK = Path('data/local_user/Documents/Codex/2026-10-21/codex-threads-01a09816-bcbe-7251-adf2')
PRIOR = Path('data/local_user/Documents/Codex/2026-09-13/gse297945-home-zym-bpd-huaian-public')
SCISSOR = TASK / 'outputs' / 'BPD_article_and_Scissor' / 'P14_multicohort_Scissor_20261023'
HUAIAN = TASK / 'outputs' / 'BPD_article_and_Scissor' / 'P14_Huaian_formal_Scissor'
OLD = TASK / 'outputs' / 'BPD_article_and_Scissor' / 'analysis_package'
LEGACY = PRIOR / 'manuscript_figures_1_7_20261018'
CROSS = PRIOR / 'cross_omics_20261019'
CAND = PRIOR / 'candidate_spatial_perturbation_20261019'
VS = PRIOR / 'ICAM1_FTH1_virtual_screening_20261020'
SPATIAL = PRIOR / 'outlier_removed_results'
OUT = TASK / 'outputs' / 'BPD_submission_figures_20261023'
MAIN = OUT / 'main_figures'
SUPP = OUT / 'supplementary_figures'
PREVIEW = OUT / 'preview'
SOURCE = OUT / 'source_data'
for d in (OUT, MAIN, SUPP, PREVIEW, SOURCE):
    d.mkdir(parents=True, exist_ok=True)
COL = {'navy': '#3C5488', 'red': '#E64B35', 'teal': '#00A087', 'cyan': '#4DBBD5', 'salmon': '#F39B7F', 'slate': '#8491B4', 'mint': '#91D1C2', 'scarlet': '#DC0000', 'brown': '#7E6148', 'sand': '#B09C85', 'purple': '#8C6BB1', 'gold': '#E5A000', 'green': '#2E8B57', 'ink': '#252525', 'gray': '#BDBDBD', 'light': '#F5F6F7', 'plus': '#D73027', 'minus': '#4575B4', 'neutral': '#D9D9D9', 'case': '#E64B35', 'control': '#4DBBD5'}
NATURE = [COL[k] for k in ('navy', 'red', 'teal', 'cyan', 'salmon', 'slate', 'mint', 'purple', 'gold', 'brown')]
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.1, 'axes.titlesize': 9.2, 'axes.labelsize': 8.1, 'xtick.labelsize': 7.2, 'ytick.labelsize': 7.2, 'legend.fontsize': 7.0, 'axes.linewidth': 0.65, 'axes.edgecolor': '#4C4C4C', 'axes.labelcolor': COL['ink'], 'text.color': COL['ink'], 'xtick.color': COL['ink'], 'ytick.color': COL['ink'], 'figure.facecolor': 'white', 'axes.facecolor': 'white', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.facecolor': 'white'})

def clean_axis(ax, grid_axis: str | None=None):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color='#EAECEE', lw=0.55, zorder=0)
    ax.set_axisbelow(True)

def add_panel_label(ax, label: str, title: str | None=None, color: str=COL['navy']):
    ax.text(-0.03, 1.012, label, transform=ax.transAxes, fontsize=11.5, fontweight='bold', ha='left', va='bottom', color='white', bbox=dict(boxstyle='round,pad=0.22,rounding_size=0.08', fc=color, ec='none'), zorder=20, clip_on=False)
    if title:
        ax.text(0.055, 1.02, title, transform=ax.transAxes, fontsize=9.2, fontweight='bold', ha='left', va='bottom', color=COL['ink'], clip_on=False)

def add_figure_header(fig, title: str, subtitle: str, color: str=COL['navy']):
    fig.text(0.015, 0.987, title, ha='left', va='top', fontsize=15.0, fontweight='bold', color=COL['ink'])
    fig.text(0.015, 0.956, subtitle, ha='left', va='top', fontsize=8.5, color='#555555')
    fig.add_artist(plt.Line2D([0.015, 0.985], [0.942, 0.942], transform=fig.transFigure, color=color, lw=3.0))

def crop_white(path: Path, pad: int=10) -> Image.Image:
    img = Image.open(path).convert('RGB')
    bg = Image.new('RGB', img.size, 'white')
    diff = ImageChops.difference(img, bg).convert('L')
    diff = diff.point(lambda p: 0 if p < 7 else p)
    box = diff.getbbox()
    if box:
        left = max(0, box[0] - pad)
        top = max(0, box[1] - pad)
        right = min(img.width, box[2] + pad)
        bottom = min(img.height, box[3] + pad)
        img = img.crop((left, top, right, bottom))
    return img

def strip_embedded_header(img: Image.Image, trim_top: float=0.075) -> Image.Image:
    """Remove legacy panel letters/titles before adding the unified outer label."""
    if trim_top <= 0:
        return img
    top = min(img.height - 2, max(0, int(round(img.height * trim_top))))
    return crop_white_image(img.crop((0, top, img.width, img.height)), pad=4)

def crop_white_image(img: Image.Image, pad: int=10) -> Image.Image:
    img = img.convert('RGB')
    bg = Image.new('RGB', img.size, 'white')
    diff = ImageChops.difference(img, bg).convert('L')
    diff = diff.point(lambda p: 0 if p < 7 else p)
    box = diff.getbbox()
    if box:
        left = max(0, box[0] - pad)
        top = max(0, box[1] - pad)
        right = min(img.width, box[2] + pad)
        bottom = min(img.height, box[3] + pad)
        img = img.crop((left, top, right, bottom))
    return img

def image_panel(ax, path: Path, label: str, title: str | None=None, color: str=COL['navy'], trim_top: float=0.075):
    if not path.exists():
        ax.set_facecolor('#FAFAFA')
        ax.text(0.5, 0.5, 'Source panel unavailable', ha='center', va='center', color='#777777')
    else:
        ax.imshow(strip_embedded_header(crop_white(path), trim_top))
    ax.axis('off')
    add_panel_label(ax, label, title, color)

def save_bundle(fig, folder: Path, stem: str):
    fig.subplots_adjust(top=0.895)
    pdf = folder / f'{stem}.pdf'
    png = folder / f'{stem}.png'
    tif = folder / f'{stem}.tiff'
    fig.savefig(pdf, bbox_inches='tight')
    fig.savefig(png, dpi=450, bbox_inches='tight')
    plt.close(fig)
    im = Image.open(png).convert('RGB')
    im.save(tif, compression='tiff_lzw', dpi=(450, 450))
    shutil.copy2(png, PREVIEW / png.name)
    return (pdf, png, tif)

def read_csv(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path)
    except gzip.BadGzipFile:
        return pd.read_csv(path, compression=None)

def wrap_labels(values, width=24):
    return ['\n'.join(textwrap.wrap(str(x), width=width, break_long_words=False)) for x in values]

def panel_study_flow(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis('off')
    stages = [(0.02, 0.57, 0.2, 0.28, COL['navy'], 'MULTI-COHORT\nPHENOTYPE', '6 studies\n8 contrasts\n94 lungs'), (0.27, 0.57, 0.2, 0.28, COL['red'], 'CELL-STATE\nMAPPING', '72,109 cells\nwhole atlas\n+ epithelial'), (0.52, 0.57, 0.2, 0.28, COL['teal'], 'SPATIAL\nASSEMBLY', 'global niche\nprogram\nMCN'), (0.77, 0.57, 0.2, 0.28, COL['purple'], 'TARGET\nPRIORITIZATION', 'cross-omics\nvirtual KO/OE\nscreening')]
    for i, (x, y, w, h, c, head, body) in enumerate(stages):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.014,rounding_size=0.025', fc='#FFFFFF', ec=c, lw=1.8))
        ax.add_patch(FancyBboxPatch((x, y + h - 0.085), w, 0.085, boxstyle='round,pad=0.014,rounding_size=0.025', fc=c, ec=c, lw=0))
        ax.text(x + w / 2, y + h - 0.043, head, ha='center', va='center', fontsize=7.0, fontweight='bold', color='white')
        ax.text(x + w / 2, y + 0.095, body, ha='center', va='center', fontsize=7.0, color=COL['ink'], linespacing=1.3)
        if i < len(stages) - 1:
            ax.add_patch(FancyArrowPatch((x + w + 0.008, y + h / 2), (stages[i + 1][0] - 0.008, y + h / 2), arrowstyle='-|>', mutation_scale=10, lw=1.2, color='#6F6F6F'))
    ax.text(0.5, 0.37, 'External phenotype -> disease-linked cell states -> tissue niche -> testable intervention', ha='center', va='center', fontsize=8.0, fontweight='bold')
    ax.text(0.5, 0.19, 'Central model', ha='center', va='center', fontsize=7.2, color='#666666')
    ax.text(0.5, 0.08, 'stress-primed epithelium  +  activated macrophage  +  fibrovascular uncoupling', ha='center', va='center', fontsize=8.0, color=COL['red'], fontweight='bold')

def panel_manifest(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'multicohort_manifest.csv')
    d = d.iloc[::-1].copy()
    y = np.arange(len(d))
    ax.barh(y, d['n_control'], color=COL['control'], edgecolor='white', height=0.72, label='Room air')
    ax.barh(y, d['n_case'], left=d['n_control'], color=COL['case'], edgecolor='white', height=0.72, label='Hyperoxia/BPD')
    ax.set_yticks(y, wrap_labels(d['cohort'], 20))
    ax.set_xlabel('Whole-lung samples')
    ax.legend(frameon=False, ncol=2, loc='lower right')
    ax.text(0.99, 0.9, '47 control | 47 case', transform=ax.transAxes, ha='right', va='top', fontsize=6.8, fontweight='bold')
    clean_axis(ax, 'x')

def panel_pca(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'bulk_PCA_after_correction.csv')
    cohorts = list(pd.unique(d['cohort']))
    cmap = dict(zip(cohorts, NATURE * 2))
    for cohort, sub in d.groupby('cohort'):
        for group, marker in [('Control', 'o'), ('Case', '^')]:
            s = sub[sub['group'] == group]
            if len(s):
                ax.scatter(s['PC1'], s['PC2'], s=24, marker=marker, c=cmap[cohort], edgecolors='white', linewidths=0.35, alpha=0.88)
    ax.axhline(0, color='#DDDDDD', lw=0.5)
    ax.axvline(0, color='#DDDDDD', lw=0.5)
    ax.set_xlabel('PC1 (cohort-corrected)')
    ax.set_ylabel('PC2')
    handles = [plt.Line2D([], [], marker='o', ls='', color='#666666', label='Control', ms=4), plt.Line2D([], [], marker='^', ls='', color='#666666', label='Case', ms=4)]
    ax.legend(handles=handles, frameon=False, loc='upper right')
    clean_axis(ax)

def panel_loco(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'leave_one_cohort_out_signature_validation.csv')
    d = d.sort_values('auc', ascending=True)
    colors = [COL['red'] if x < 0.5 else COL['teal'] for x in d['auc']]
    y = np.arange(len(d))
    ax.hlines(y, 0.5, d['auc'], color=colors, lw=2.0)
    ax.scatter(d['auc'], y, c=colors, s=38, edgecolor='white', lw=0.6, zorder=3)
    ax.axvline(0.5, ls='--', color='#888888', lw=0.8)
    ax.axvline(d['auc'].mean(), ls=':', color=COL['navy'], lw=1.3)
    ax.set_yticks(y, wrap_labels(d['cohort'], 20))
    ax.set_xlim(0.25, 1.04)
    ax.set_xlabel('Leave-one-cohort-out AUROC')
    ax.text(d['auc'].mean(), len(d) - 1.1, f"mean {d['auc'].mean():.3f}", ha='right', va='top', color=COL['navy'], fontsize=6.8, fontweight='bold')
    clean_axis(ax, 'x')

def panel_volcano(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'multicohort_corrected_case_vs_control_DE.csv')
    d['mlog10'] = -np.log10(np.clip(d['adj.P.Val'].astype(float), 1e-300, 1))
    sig = d['adj.P.Val'].astype(float) < 0.05
    cols = np.where(~sig, '#CFCFCF', np.where(d['logFC'] > 0, COL['red'], COL['navy']))
    ax.scatter(d['logFC'], d['mlog10'], s=2.6, c=cols, alpha=0.62, linewidths=0, rasterized=True)
    ax.axvline(0, color='#888888', lw=0.6)
    top = pd.concat([d.nlargest(5, 'logFC'), d.nsmallest(5, 'logFC')]).drop_duplicates('gene')
    for _, r in top.iterrows():
        ax.text(r['logFC'], r['mlog10'] + 0.4, r['gene'], fontsize=5.5, ha='center', va='bottom')
    ax.set_xlabel('Corrected log2 fold change')
    ax.set_ylabel('-log10(FDR)')
    ax.text(0.02, 0.98, f'FDR < 0.05: {sig.sum():,} genes', transform=ax.transAxes, va='top', fontsize=6.6, fontweight='bold')
    clean_axis(ax)

def panel_model(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis('off')
    nodes = [(0.015, COL['red'], 'O2 / ROS', 'external injury'), (0.215, COL['gold'], 'Stress-primed AT2', 'Cdkn1a+ / MHCII+'), (0.415, COL['teal'], 'Activated macrophage', 'AM / SPP1+'), (0.615, COL['purple'], 'Fibrovascular\nuncoupling', 'ECM + vessel loss'), (0.815, COL['navy'], 'Pathological niche', 'failed alveolarization')]
    w, h, y = (0.17, 0.43, 0.34)
    for x, c, head, body in nodes:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.012,rounding_size=0.025', fc='#FFFFFF', ec=c, lw=1.5))
        ax.add_patch(FancyBboxPatch((x, y + h - 0.15), w, 0.15, boxstyle='round,pad=0.012,rounding_size=0.025', fc=c, ec=c, lw=0))
        ax.text(x + w / 2, y + h - 0.075, head, ha='center', va='center', color='white', fontsize=6.6, fontweight='bold', linespacing=1.05)
        ax.text(x + w / 2, y + 0.115, body, ha='center', va='center', fontsize=6.0, color='#555555')
    for i in range(len(nodes) - 1):
        x1 = nodes[i][0] + w + 0.006
        x2 = nodes[i + 1][0] - 0.006
        ax.add_patch(FancyArrowPatch((x1, y + h / 2), (x2, y + h / 2), arrowstyle='-|>', mutation_scale=10, lw=1.25, color='#666666'))
    ax.add_patch(FancyArrowPatch((0.89, y + 0.02), (0.3, y + 0.02), arrowstyle='-|>', mutation_scale=10, lw=1.0, color=COL['red'], connectionstyle='arc3,rad=-0.25', alpha=0.8))
    ax.text(0.6, 0.08, 'self-reinforcing epithelial-immune-stromal niche', ha='center', va='center', fontsize=6.4, color=COL['red'], fontweight='bold')

def panel_umap(ax, assignments: Path, title_note: str=''):
    d = read_csv(assignments)
    order = ['Neutral', 'Scissor-', 'Scissor+']
    colors = {'Neutral': COL['neutral'], 'Scissor-': COL['minus'], 'Scissor+': COL['plus']}
    sizes = {'Neutral': 0.22, 'Scissor-': 0.55, 'Scissor+': 0.55}
    for cls in order:
        s = d[d['scissor_class'] == cls]
        ax.scatter(s['UMAP_1'], s['UMAP_2'], s=sizes[cls], c=colors[cls], alpha=0.78 if cls != 'Neutral' else 0.35, linewidths=0, rasterized=True, label=cls)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.legend(frameon=False, markerscale=7, ncol=3, loc='lower center', bbox_to_anchor=(0.5, -0.03))
    if title_note:
        ax.text(0.01, 0.99, title_note, transform=ax.transAxes, ha='left', va='top', fontsize=6.3, color='#555555')

def _status_pivot(path: Path, label_level: str):
    d = read_csv(path)
    d = d[d['label_level'] == label_level]
    p = d.pivot_table(index='label', columns='scissor_class', values='fraction', aggfunc='first').fillna(0)
    for c in ['Scissor-', 'Neutral', 'Scissor+']:
        if c not in p:
            p[c] = 0
    return p

def panel_diverging_fraction(ax, status_path: Path, level: str, max_types: int | None=None, annotate: bool=False):
    p = _status_pivot(status_path, level)
    p = p.sort_values('Scissor+', ascending=True)
    if max_types:
        p = p.tail(max_types)
    y = np.arange(len(p))
    ax.barh(y, -100 * p['Scissor-'], color=COL['minus'], height=0.72, label='Scissor-')
    ax.barh(y, 100 * p['Scissor+'], color=COL['plus'], height=0.72, label='Scissor+')
    ax.axvline(0, color='#555555', lw=0.6)
    ax.set_yticks(y, wrap_labels(p.index, 23))
    m = max(5, math.ceil(max(abs(-100 * p['Scissor-']).max(), (100 * p['Scissor+']).max()) / 5) * 5)
    ax.set_xlim(-m * 1.15, m * 1.15)
    ticks = ax.get_xticks()
    ax.set_xticks(ticks)
    ax.set_xticklabels([f'{abs(x):g}' for x in ticks])
    ax.set_xlabel('Selected cells (%)')
    if annotate:
        for i, (minus, plus) in enumerate(zip(p['Scissor-'], p['Scissor+'])):
            if plus > 0.02:
                ax.text(100 * plus + m * 0.02, i, f'{100 * plus:.1f}', va='center', fontsize=5.5, color=COL['plus'])
    ax.legend(frameon=False, ncol=2, loc='lower right')
    clean_axis(ax, 'x')

def panel_enrichment(ax):
    d = read_csv(SCISSOR / 'comparison' / 'tables' / 'new_full_complete_enrichment.csv')
    d = d[d['label_level'] == 'primary'].copy()
    d['sig'] = -np.log10(np.clip(d['fdr'].astype(float), 1e-60, 1))
    order = d[d['target'] == 'Scissor+'].sort_values('log2_odds_ratio_corrected')['label'].tolist()
    ypos = {lab: i for i, lab in enumerate(order)}
    for target, color in [('Scissor-', COL['minus']), ('Scissor+', COL['plus'])]:
        s = d[d['target'] == target]
        ax.scatter(s['log2_odds_ratio_corrected'], [ypos[x] for x in s['label']], s=8 + 2.2 * np.clip(s['sig'], 0, 25), c=color, alpha=0.82, edgecolor='white', lw=0.35, label=target)
    ax.axvline(0, color='#777777', ls='--', lw=0.7)
    ax.set_yticks(range(len(order)), wrap_labels(order, 22))
    ax.set_xlabel('Corrected log2 odds ratio')
    ax.legend(frameon=False, ncol=2, loc='lower right')
    clean_axis(ax, 'x')

def panel_myeloid(ax):
    panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_full_myeloid_v2_status.csv', 'myeloid_v2', annotate=True)

def panel_confusion(ax, path: Path, row: str, col: str, val: str='Freq', cmap='Purples'):
    d = read_csv(path)
    order = ['Scissor-', 'Neutral', 'Scissor+']
    p = d.pivot_table(index=row, columns=col, values=val, aggfunc='sum').reindex(index=order, columns=order).fillna(0)
    sns.heatmap(p, annot=True, fmt='.0f', cmap=cmap, cbar=False, linewidths=0.7, linecolor='white', ax=ax, annot_kws={'fontsize': 7})
    ax.set_xlabel(col.replace('_', ' ').title())
    ax.set_ylabel(row.replace('_', ' ').title())
    ax.tick_params(axis='x', rotation=0)
    ax.tick_params(axis='y', rotation=0)

def panel_huaian_program(ax):
    d = read_csv(HUAIAN / 'comparison' / 'results' / 'program_shift_ScissorPos_minus_ScissorNeg.csv')
    programs = list(pd.unique(d['program']))
    datasets = list(pd.unique(d['dataset']))
    ybase = np.arange(len(programs))
    offs = np.linspace(-0.15, 0.15, len(datasets))
    for off, ds, color in zip(offs, datasets, [COL['teal'], COL['purple'], COL['red']]):
        s = d[d['dataset'] == ds].set_index('program').reindex(programs)
        ax.scatter(s['delta_pos_minus_neg'], ybase + off, s=32, c=color, edgecolor='white', lw=0.5, label=ds, zorder=3)
    ax.axvline(0, color='#777777', lw=0.7)
    ax.set_yticks(ybase, wrap_labels(programs, 20))
    ax.set_xlabel('Scissor+ minus Scissor- program score')
    ax.legend(frameon=False, loc='lower right')
    clean_axis(ax, 'x')

def panel_scissor_summary_cards(ax):
    ax.axis('off')
    cards = [(0.02, 0.55, 0.3, 0.34, COL['navy'], 'WHOLE ATLAS', '72,109 cells\n6,377 Scissor+\n5,588 Scissor-'), (0.35, 0.55, 0.3, 0.34, COL['red'], 'EPITHELIAL', '14,752 cells\n1,140 Scissor+\n922 Scissor-'), (0.68, 0.55, 0.3, 0.34, COL['teal'], 'DIRECTION', '84.6% agreement\nkappa 0.31\n0 sign reversals'), (0.02, 0.1, 0.3, 0.3, COL['gold'], 'BULK', '12,334 genes\n47 case / 47 control\nLOCO mean 0.875'), (0.35, 0.1, 0.3, 0.3, COL['purple'], 'MYELOID', 'Activated AM 84.5%\nSPP1+ macrophage 68.8%\nClassical mono 0%'), (0.68, 0.1, 0.3, 0.3, COL['cyan'], 'EPITHELIAL STATE', 'Cdkn1a+ primed 27.4%\nMHCII+ primed 14.5%\nKrt8+ DATP 3.8%')]
    for x, y, w, h, c, head, body in cards:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.012,rounding_size=0.02', fc='#FFFFFF', ec=c, lw=1.4))
        ax.add_patch(FancyBboxPatch((x, y + h - 0.075), w, 0.075, boxstyle='round,pad=0.012,rounding_size=0.02', fc=c, ec=c, lw=0))
        ax.text(x + w / 2, y + h - 0.038, head, ha='center', va='center', color='white', fontweight='bold', fontsize=6.8)
        ax.text(x + w / 2, y + (h - 0.075) / 2, body, ha='center', va='center', fontsize=6.5, linespacing=1.35)

def panel_audit(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'GSE228125_GEO_vs_internal_label_audit.csv')
    n = len(d)
    ax.axis('off')
    ax.add_patch(FancyBboxPatch((0.03, 0.53), 0.43, 0.38, boxstyle='round,pad=0.02', fc='#FFF3F0', ec=COL['red'], lw=1.4))
    ax.text(0.245, 0.82, 'GEO title audit', ha='center', va='center', fontweight='bold', color=COL['red'], fontsize=8)
    ax.text(0.245, 0.66, f'{n}/{n} entries discordant', ha='center', va='center', fontsize=10.5, fontweight='bold')
    ax.add_patch(FancyBboxPatch((0.54, 0.53), 0.43, 0.38, boxstyle='round,pad=0.02', fc='#ECF8F4', ec=COL['teal'], lw=1.4))
    ax.text(0.755, 0.82, 'Internal-file labels', ha='center', va='center', fontweight='bold', color=COL['teal'], fontsize=8)
    ax.text(0.755, 0.66, 'LOCO AUROC\n0.00  ->  1.00', ha='center', va='center', fontsize=10, fontweight='bold')
    ax.text(0.5, 0.28, 'WT_HO / WT_NO labels were recovered from expression-file headers', ha='center', va='center', fontsize=7.0, color='#555555')

def panel_spearman(ax):
    d = read_csv(SCISSOR / 'bulk_qc' / 'tables' / 'cohort_logFC_spearman_matrix.csv')
    idx = d.iloc[:, 0].astype(str)
    m = d.iloc[:, 1:].apply(pd.to_numeric, errors='coerce')
    m.index = idx
    sns.heatmap(m, cmap=sns.diverging_palette(240, 10, as_cmap=True), center=0, vmin=-1, vmax=1, square=True, linewidths=0.4, linecolor='white', cbar_kws={'label': 'Spearman rho', 'shrink': 0.7}, ax=ax)
    ax.tick_params(axis='x', rotation=45)
    ax.tick_params(axis='y', rotation=0)
    ax.set_xlabel('')
    ax.set_ylabel('')

def panel_old_new(ax):
    d = read_csv(SCISSOR / 'comparison' / 'tables' / 'old_vs_new_by_all_20_celltypes.csv')
    numeric = [c for c in d.columns if 'fraction' in c.lower() and 'plus' in c.lower()]
    if len(numeric) >= 2:
        xcol, ycol = numeric[:2]
    else:
        xcol = [c for c in d.columns if 'old' in c.lower() and 'pos' in c.lower()][0]
        ycol = [c for c in d.columns if 'new' in c.lower() and 'pos' in c.lower()][0]
    label = 'label' if 'label' in d.columns else d.columns[0]
    x = 100 * pd.to_numeric(d[xcol], errors='coerce')
    y = 100 * pd.to_numeric(d[ycol], errors='coerce')
    ax.scatter(x, y, c=NATURE[:len(d)] if len(d) <= len(NATURE) else COL['purple'], s=34, edgecolor='white', lw=0.5)
    lim = max(np.nanmax(x), np.nanmax(y), 1) * 1.08
    ax.plot([0, lim], [0, lim], ls='--', color='#999999', lw=0.8)
    for i, r in d.iterrows():
        if x.iloc[i] > np.nanquantile(x, 0.7) or y.iloc[i] > np.nanquantile(y, 0.7):
            ax.text(x.iloc[i], y.iloc[i], str(r[label]), fontsize=5.4)
    ax.set_xlabel('Old GSE97804-only Scissor+ (%)')
    ax.set_ylabel('New multi-cohort Scissor+ (%)')
    clean_axis(ax)

def panel_kl26(ax):
    d = read_csv(OLD / 'results' / 'Scissor_KL26_sensitivity_stability.csv')
    x = np.arange(len(d))
    ax.bar(x, d['jaccard'], color=[COL['plus'], COL['minus']], width=0.6)
    for i, r in d.iterrows():
        ax.text(i, r['jaccard'] + 0.02, f"{r['jaccard']:.2f}", ha='center', fontsize=7, fontweight='bold')
    ax.set_xticks(x, d['comparison'])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel('Cell-label Jaccard')
    clean_axis(ax, 'y')

def panel_scissor_input(ax):
    rows = []
    for name, path in [('Whole atlas', SCISSOR / 'full' / 'results' / 'input_qc_summary.csv'), ('Epithelial', SCISSOR / 'epithelial' / 'results' / 'input_qc_summary.csv')]:
        d = read_csv(path)
        r = d.iloc[0].to_dict()
        rows.append((name, r))
    ax.axis('off')
    ax.text(0.02, 0.95, 'Input and model audit', fontsize=9, fontweight='bold', va='top')
    y = 0.78
    for i, (name, r) in enumerate(rows):
        c = [COL['navy'], COL['red']][i]
        ax.add_patch(FancyBboxPatch((0.04, y - 0.2), 0.92, 0.19, boxstyle='round,pad=0.012', fc='#FFFFFF', ec=c, lw=1.2))
        ax.text(0.07, y - 0.05, name, color=c, fontweight='bold', fontsize=8)
        txt = ' | '.join([f'{k}: {v}' for k, v in list(r.items())[:6]])
        ax.text(0.07, y - 0.13, '\n'.join(textwrap.wrap(txt, 62)), fontsize=6.1, color='#555555', va='center')
        y -= 0.29

def image_grid_figure(title, subtitle, items, nrows, ncols, figsize=(15, 10), accent=COL['navy']):
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    axes = np.atleast_1d(axes).ravel()
    add_figure_header(fig, title, subtitle, accent)
    for i, ax in enumerate(axes):
        if i < len(items):
            item = items[i]
            if callable(item[0]):
                item[0](ax)
                add_panel_label(ax, item[1], item[2], item[3] if len(item) > 3 else accent)
            else:
                image_panel(ax, Path(item[0]), item[1], item[2], item[3] if len(item) > 3 else accent, item[4] if len(item) > 4 else 0.075)
        else:
            ax.axis('off')
    fig.tight_layout(rect=(0.01, 0.01, 0.99, 0.9), h_pad=2.4, w_pad=1.4)
    return fig

def legacy_panel(fig_no: int, filename: str) -> Path:
    d = next(LEGACY.glob(f'Figure{fig_no}_*'))
    return d / 'panels' / filename

def make_main_figure_1():
    fig = plt.figure(figsize=(15.4, 10.6))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.52], hspace=0.43, wspace=0.34)
    add_figure_header(fig, 'Figure 1 | A reproducible multi-cohort BPD phenotype anchors the study', 'Six neonatal lung studies define an external disease axis before cell-state and spatial mapping', COL['navy'])
    ax_a = fig.add_subplot(gs[0, 0:2])
    panel_study_flow(ax_a)
    add_panel_label(ax_a, 'A', 'Study design', COL['navy'])
    ax_b = fig.add_subplot(gs[0, 2])
    panel_manifest(ax_b)
    add_panel_label(ax_b, 'B', 'Balanced multi-cohort phenotype', COL['navy'])
    ax_d = fig.add_subplot(gs[0, 3])
    panel_loco(ax_d)
    add_panel_label(ax_d, 'D', 'Leave-one-cohort-out validation', COL['navy'])
    ax_c = fig.add_subplot(gs[1, 0])
    panel_pca(ax_c)
    add_panel_label(ax_c, 'C', 'Phenotype-preserving correction', COL['navy'])
    ax_e = fig.add_subplot(gs[1, 1])
    panel_volcano(ax_e)
    add_panel_label(ax_e, 'E', 'Shared whole-lung disease signal', COL['navy'])
    ax_f = fig.add_subplot(gs[1, 2])
    image_panel(ax_f, CROSS / 'figures' / 'FigB_cross_species_forest.png', 'F', 'Cross-species transcript evidence', COL['teal'])
    ax_g = fig.add_subplot(gs[1, 3])
    image_panel(ax_g, CROSS / 'figures' / 'FigG_candidate_evidence_matrix.png', 'G', 'Orthogonal evidence matrix', COL['purple'])
    ax_h = fig.add_subplot(gs[2, :])
    panel_model(ax_h)
    add_panel_label(ax_h, 'H', 'Working model', COL['red'])
    fig.subplots_adjust(left=0.055, right=0.985, bottom=0.04, top=0.895)
    return save_bundle(fig, MAIN, 'Main_Figure1_multicohort_phenotype')

def make_main_figure_2():
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 9.2))
    add_figure_header(fig, 'Figure 2 | Phenotype-guided mapping resolves multicellular BPD states', 'Whole-atlas and compartment-restricted Scissor analyses use one consistent cell-level result table', COL['red'])
    panel_umap(axes[0, 0], SCISSOR / 'full' / 'results' / 'Scissor_multicohort_full_cell_assignments.csv.gz', '6,377 Scissor+ | 5,588 Scissor-')
    add_panel_label(axes[0, 0], 'A', 'Whole-atlas Scissor map', COL['red'])
    panel_diverging_fraction(axes[0, 1], SCISSOR / 'comparison' / 'tables' / 'new_full_complete_status_tables.csv', 'primary')
    add_panel_label(axes[0, 1], 'B', 'All 20 cell classes', COL['red'])
    panel_enrichment(axes[0, 2])
    add_panel_label(axes[0, 2], 'C', 'Complete enrichment landscape', COL['purple'])
    panel_myeloid(axes[0, 3])
    add_panel_label(axes[0, 3], 'D', 'State-specific myeloid signal', COL['teal'])
    panel_umap(axes[1, 0], SCISSOR / 'epithelial' / 'results' / 'Scissor_multicohort_epithelial_cell_assignments.csv.gz', '1,140 Scissor+ | 922 Scissor-')
    add_panel_label(axes[1, 0], 'E', 'Epithelial-restricted Scissor map', COL['red'])
    panel_diverging_fraction(axes[1, 1], SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_status_tables.csv', 'primary', annotate=True)
    add_panel_label(axes[1, 1], 'F', 'Five epithelial states', COL['gold'])
    panel_confusion(axes[1, 2], SCISSOR / 'comparison' / 'tables' / 'full_vs_epithelial_same_cell_confusion.csv', 'full_status', 'epithelial_status')
    axes[1, 2].text(0.5, -0.2, 'Agreement 84.6% | kappa 0.31 | no +/- reversals', transform=axes[1, 2].transAxes, ha='center', fontsize=6.5, fontweight='bold')
    add_panel_label(axes[1, 2], 'G', 'Same-cell directional consistency', COL['purple'])
    panel_huaian_program(axes[1, 3])
    add_panel_label(axes[1, 3], 'H', 'Huaian program-level support', COL['cyan'])
    fig.tight_layout(rect=(0.01, 0.02, 0.99, 0.9), h_pad=2.5, w_pad=1.45)
    return save_bundle(fig, MAIN, 'Main_Figure2_multicohort_Scissor')

def make_main_figure_3():
    items = [(legacy_panel(2, 'A_Epithelial_subclusters.png'), 'A', 'Refined epithelial states', COL['gold']), (lambda ax: panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_status_tables.csv', 'fine', annotate=True), 'B', 'Scissor across 13 states', COL['red']), (legacy_panel(2, 'D_Condition_specific_trajectory.png'), 'C', 'Condition-specific trajectories', COL['purple']), (legacy_panel(2, 'F_TF_activity.png'), 'D', 'State-regulatory programs', COL['navy']), (legacy_panel(2, 'G_Communication_network.png'), 'E', 'Epithelial communication', COL['teal']), (legacy_panel(2, 'I_Pathway_ranking.png'), 'F', 'Pathway hierarchy', COL['gold'])]
    fig = image_grid_figure('Figure 3 | Stress priming defines a pre-DATP epithelial repair bottleneck', 'Refined state mapping, trajectories and signaling separate stress-primed AT2 from the heterogeneous DATP compartment', items, 2, 3, (16.4, 9.6), COL['gold'])
    return save_bundle(fig, MAIN, 'Main_Figure3_epithelial_bottleneck')

def make_main_figure_4():
    items = [(legacy_panel(4, 'A_Myeloid_subclusters.png'), 'A', 'Myeloid states', COL['teal']), (panel_myeloid, 'B', 'Activated AM and SPP1+ macrophages', COL['red']), (legacy_panel(4, 'C_Sample_composition.png'), 'C', 'Sample-level composition', COL['cyan']), (legacy_panel(4, 'D_Condition_specific_trajectory.png'), 'D', 'Condition-specific trajectories', COL['purple']), (legacy_panel(4, 'G_Myeloid_communication.png'), 'E', 'Myeloid communication', COL['teal']), (legacy_panel(4, 'I_Macrophage_spatial_MCN.png'), 'F', 'Macrophage spatial context', COL['purple'])]
    fig = image_grid_figure('Figure 4 | Activated alveolar and SPP1+ macrophages reshape the injury niche', 'The BPD phenotype is concentrated in macrophage states rather than uniformly across the myeloid compartment', items, 2, 3, (16.4, 9.6), COL['teal'])
    return save_bundle(fig, MAIN, 'Main_Figure4_macrophage_states')

def make_main_figure_5():
    items = [(legacy_panel(3, 'A_Fibroblast_subclusters.png'), 'A', 'Fibroblast states', COL['purple']), (lambda ax: panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_full_complete_status_tables.csv', 'compartment', annotate=True), 'B', 'Disease and homeostatic compartments', COL['red']), (legacy_panel(3, 'B_Key_gene_localization.png'), 'C', 'Key stromal genes', COL['gold']), (legacy_panel(3, 'E_Sample_proportions.png'), 'D', 'Sample-level state abundance', COL['cyan']), (legacy_panel(3, 'G_Fibroblast_trajectory.png'), 'E', 'Fibroblast trajectories', COL['purple']), (legacy_panel(5, 'I_Cross_dataset_pathway_agreement.png'), 'F', 'Cross-dataset pathway agreement', COL['gold'])]
    fig = image_grid_figure('Figure 5 | Fibroblast activation is uncoupled from vascular and smooth-muscle homeostasis', 'Opposing phenotype associations connect aberrant stromal repair with loss of alveolar structural support', items, 2, 3, (16.4, 9.6), COL['purple'])
    return save_bundle(fig, MAIN, 'Main_Figure5_fibrovascular_uncoupling')

def make_main_figure_6():
    items = [(legacy_panel(6, 'A_Mouse_spatial_domains.png'), 'A', 'Mouse spatial domains', COL['teal']), (legacy_panel(6, 'B_Program_domain_identity.png'), 'B', 'Program-domain identity', COL['navy']), (legacy_panel(6, 'G_Niche_group_effects.png'), 'C', 'Sample-level niche effects', COL['red']), (legacy_panel(6, 'I_Spatial_program_fractions.png'), 'D', 'Spatial program effects', COL['gold']), (legacy_panel(6, 'H_Target_cell_MCN_effects.png'), 'E', 'Target-cell microenvironments', COL['cyan']), (legacy_panel(7, 'A_Human_spatial_domains.png'), 'F', 'Human BPD spatial domains', COL['purple'])]
    fig = image_grid_figure('Figure 6 | Multiscale spatial analysis assembles a persistent pathological niche', 'Global niches, functional programs and target-cell microenvironments connect epithelial, macrophage, stromal and vascular states', items, 2, 3, (16.8, 9.8), COL['teal'])
    return save_bundle(fig, MAIN, 'Main_Figure6_multiscale_spatial_niche')

def make_main_figure_7():
    items = [(CROSS / 'figures' / 'FigB_cross_species_forest.png', 'A', 'Cross-species effects', COL['navy']), (CROSS / 'figures' / 'FigC_cross_tissue_heatmap.png', 'B', 'Cross-tissue validation', COL['cyan']), (CAND / 'Figure1_scRNA_candidate_atlas' / 'F_candidate_disease_effect_heatmap.png', 'C', 'Cell-state candidate effects', COL['red']), (CAND / 'Figure2_mouse_spatial_candidates' / 'C_candidate_expression_celltype_heatmap.png', 'D', 'Mouse spatial cell context', COL['teal']), (CAND / 'Figure3_human_spatial_candidates' / 'C_human_candidate_celltype_heatmap.png', 'E', 'Human spatial cell context', COL['purple']), (CAND / 'Figure4_virtual_perturbation' / 'D_virtual_KO_disease_alignment.png', 'F', 'Virtual KO alignment', COL['gold']), (CAND / 'Figure5_integrated_TF_mechanism' / 'E_integrated_candidate_prioritization.png', 'G', 'Integrated target priority', COL['red']), (CAND / 'Figure5_integrated_TF_mechanism' / 'C_TF_TFRC_ferroptosis_BPD_mechanism.png', 'H', 'Iron-handling mechanism', COL['teal'], 0.11)]
    fig = image_grid_figure('Figure 7 | Cross-cohort convergence and virtual perturbation prioritize intervention nodes', 'Candidate ranking integrates transcriptomes, cell states, spatial context and predicted network consequences', items, 2, 4, (17.6, 9.8), COL['red'])
    return save_bundle(fig, MAIN, 'Main_Figure7_target_prioritization')

def make_optional_figure_8():
    p = VS / 'figures' / 'Figure_VS_MD5ns_integrated' / 'panels'
    names = [('Panel_A_workflow.png', 'A', 'Screening workflow'), ('Panel_B_score_violin.png', 'B', 'Docking-score distributions'), ('Panel_C_affinity_QED.png', 'C', 'Affinity and chemical quality'), ('Panel_D_structures.png', 'D', 'Prioritized complexes'), ('Panel_E_contacts.png', 'E', 'Binding-site contacts'), ('Panel_F_evidence.png', 'F', 'Integrated evidence'), ('Panel_G_protein_RMSD.png', 'G', 'Protein RMSD'), ('Panel_H_ligand_RMSD.png', 'H', 'Ligand RMSD'), ('Panel_I_RMSF.png', 'I', 'Residue fluctuations'), ('Panel_J_hotspot_occupancy.png', 'J', 'Hotspot occupancy'), ('Panel_K_contact_dynamics.png', 'K', 'Contact dynamics'), ('Panel_L_energy_or_summary.png', 'L', 'Exploratory summary')]
    items = [(p / n, lab, title, NATURE[i % len(NATURE)]) for i, (n, lab, title) in enumerate(names)]
    fig = image_grid_figure('Optional Figure 8 | Exploratory ICAM1/FTH1 virtual screening and short MD', 'This figure should remain supplementary until target engagement and functional rescue are demonstrated', items, 3, 4, (18.0, 11.0), COL['purple'])
    return save_bundle(fig, MAIN, 'Optional_Figure8_virtual_screening_MD')

def make_supp_1():
    files = [(1, 'B_Mouse_lung_atlas.png', 'A', 'Mouse lung atlas'), (1, 'C_Mouse_exposure_map.png', 'B', 'Mouse exposure map'), (1, 'D_Mouse_marker_identity.png', 'C', 'Mouse markers'), (1, 'E_Human_lung_atlas.png', 'D', 'Human lung atlas'), (1, 'F_Human_disease_map.png', 'E', 'Human disease map'), (1, 'G_Human_marker_identity.png', 'F', 'Human markers'), (1, 'H_Cross_species_programs.png', 'G', 'Cross-species programs'), (1, 'I_Concordant_redox_genes.png', 'H', 'Concordant redox genes')]
    items = [(legacy_panel(i, f), lab, title, NATURE[j % len(NATURE)], 0.14 if lab in {'G', 'H'} else 0.075) for j, (i, f, lab, title) in enumerate(files)]
    fig = image_grid_figure('Supplementary Figure 1 | Atlas annotation and cross-species identity', 'Cell annotations, exposure maps and conserved programs supporting the integrated atlas', items, 2, 4, (18.0, 7.8), COL['navy'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure1_atlas_QC_annotation')

def make_supp_2():
    items = [(panel_manifest, 'A', 'Cohort design', COL['navy']), (panel_pca, 'B', 'Corrected PCA', COL['cyan']), (panel_loco, 'C', 'LOCO validation', COL['teal']), (panel_spearman, 'D', 'Cohort logFC concordance', COL['purple']), (panel_audit, 'E', 'GSE228125 label audit', COL['red']), (panel_volcano, 'F', 'Complete differential signal', COL['gold'])]
    fig = image_grid_figure('Supplementary Figure 2 | Multi-cohort bulk harmonization and validation', 'Complete cohort design, batch correction, label audit and leave-one-cohort-out performance', items, 2, 3, (15, 8.8), COL['navy'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure2_bulk_QC_LOCO')

def make_supp_3():
    items = [(lambda ax: panel_umap(ax, SCISSOR / 'full' / 'results' / 'Scissor_multicohort_full_cell_assignments.csv.gz'), 'A', 'Whole-atlas cell assignments', COL['red']), (lambda ax: panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_full_complete_status_tables.csv', 'primary'), 'B', 'Whole-atlas selected fractions', COL['navy']), (panel_enrichment, 'C', 'Complete enrichment effects', COL['purple']), (lambda ax: panel_umap(ax, SCISSOR / 'epithelial' / 'results' / 'Scissor_multicohort_epithelial_cell_assignments.csv.gz'), 'D', 'Epithelial cell assignments', COL['gold']), (lambda ax: panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_status_tables.csv', 'fine', annotate=True), 'E', 'Complete epithelial-state profile', COL['red']), (lambda ax: panel_confusion(ax, SCISSOR / 'comparison' / 'tables' / 'full_vs_epithelial_same_cell_confusion.csv', 'full_status', 'epithelial_status'), 'F', 'Full-versus-epithelial confusion', COL['teal'])]
    fig = image_grid_figure('Supplementary Figure 3 | Complete Scissor diagnostics and untruncated statistics', 'All annotations are retained; selected fractions and odds ratios are displayed separately', items, 2, 3, (17.0, 10.2), COL['red'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure3_Scissor_diagnostics')

def make_supp_4():
    items = [(panel_old_new, 'A', 'Old versus new Scissor+ fractions', COL['red']), (lambda ax: panel_confusion(ax, SCISSOR / 'comparison' / 'tables' / 'old_GSE97804_vs_new_multicohort_confusion.csv', 'old_status', 'new_status', cmap='Blues'), 'B', 'Cell-label reclassification', COL['navy']), (panel_kl26, 'C', 'KL26 exclusion sensitivity', COL['teal']), (OLD / 'figures' / 'Panel_A.png', 'D', 'Legacy analysis design', COL['purple']), (OLD / 'figures' / 'Panel_B.png', 'E', 'Legacy bulk PCA', COL['cyan']), (OLD / 'figures' / 'Panel_C.png', 'F', 'Legacy PND7 cell map', COL['gold'])]
    fig = image_grid_figure('Supplementary Figure 4 | Legacy-model and sample-exclusion sensitivity', 'The prior single-cohort result is retained as sensitivity analysis rather than the primary disease map', items, 2, 3, (17.0, 10.0), COL['purple'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure4_Scissor_sensitivity')

def make_supp_5():
    files = [('B_State_enrichment.png', 'A', 'State enrichment'), ('C_Sample_level_composition.png', 'B', 'Sample composition'), ('D_Condition_specific_trajectory.png', 'C', 'Condition trajectories'), ('E_Shared_trajectory.png', 'D', 'Shared trajectory'), ('F_TF_activity.png', 'E', 'TF activity'), ('H_Ligand_receptor_programs.png', 'F', 'Complete ligand-receptor map'), ('I_Pathway_ranking.png', 'G', 'Pathway ranking')]
    items = [(legacy_panel(2, f), lab, title, NATURE[i % len(NATURE)]) for i, (f, lab, title) in enumerate(files)]
    items.append((lambda ax: panel_diverging_fraction(ax, SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_status_tables.csv', 'fine', annotate=True), 'H', 'Complete 13-state Scissor profile', COL['red']))
    fig = image_grid_figure('Supplementary Figure 5 | Complete epithelial state, trajectory and signaling analysis', 'Expanded evidence supporting the stress-primed pre-DATP model', items, 2, 4, (18.0, 7.9), COL['gold'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure5_epithelial_complete')

def make_supp_6():
    files = [('A_Myeloid_subclusters.png', 'A', 'Myeloid atlas'), ('B_State_enrichment.png', 'B', 'State enrichment'), ('C_Sample_composition.png', 'C', 'Sample composition'), ('D_Condition_specific_trajectory.png', 'D', 'Condition trajectories'), ('E_Shared_trajectory.png', 'E', 'Shared trajectory'), ('F_Myeloid_TF_activity.png', 'F', 'TF activity'), ('H_Myeloid_ligand_receptor_pairs.png', 'G', 'Complete ligand-receptor map'), ('I_Macrophage_spatial_MCN.png', 'H', 'Spatial MCN')]
    items = [(legacy_panel(4, f), lab, title, NATURE[i % len(NATURE)]) for i, (f, lab, title) in enumerate(files)]
    items.append((panel_myeloid, 'I', 'Multi-cohort Scissor by myeloid state', COL['red']))
    fig = image_grid_figure('Supplementary Figure 6 | Complete myeloid state and communication analysis', 'Expanded trajectories, regulatory activity, ligand-receptor programs and spatial context', items, 3, 3, (17.0, 13.2), COL['teal'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure6_myeloid_complete')

def make_supp_7():
    files = [('A_Global_interaction_number.png', 'A', 'Interaction number'), ('B_Global_interaction_strength.png', 'B', 'Interaction strength'), ('C_Global_group_comparison.png', 'C', 'Group comparison'), ('D_Global_ligand_receptor_pairs.png', 'D', 'Global ligand-receptor pairs'), ('E_Global_pathway_ranking.png', 'E', 'Pathway ranking'), ('F_Fibroblast_network.png', 'F', 'Fibroblast network'), ('G_Fibroblast_ligand_receptor_pairs.png', 'G', 'Fibroblast ligand-receptor pairs'), ('H_Myeloid_network.png', 'H', 'Myeloid network'), ('I_Cross_dataset_pathway_agreement.png', 'I', 'Cross-dataset agreement')]
    items = [(legacy_panel(5, f), lab, title, NATURE[i % len(NATURE)]) for i, (f, lab, title) in enumerate(files)]
    fig = image_grid_figure('Supplementary Figure 7 | Complete intercellular communication networks', 'Global and compartment-focused CellChat results are retained as mechanism support', items, 3, 3, (17.0, 13.2), COL['purple'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure7_CellChat_complete')

def make_supp_8():
    items = [(SPATIAL / 'Fig_concept_MCN_niche_spatial_program.png', 'A', 'Three spatial scales', COL['navy'], 0.0), (SPATIAL / 'Fig_niche_composition_no_gxz12.png', 'B', 'Niche composition', COL['teal'], 0.0), (SPATIAL / 'Fig_all_MCN_effects_no_gxz12.png', 'C', 'All MCN effects', COL['red'], 0.0), (SPATIAL / 'Fig_MCN_Alveolar_Macrophages_neighbor_heatmap.png', 'D', 'AM neighborhoods', COL['purple'], 0.0), (SPATIAL / 'Fig_MCN_Mono_Macro_neighbor_heatmap.png', 'E', 'Mono/Macro neighborhoods', COL['gold'], 0.0), (SPATIAL / 'Fig_spatial_program_sample_points_no_gxz12.png', 'F', 'Sample-level program effects', COL['cyan'], 0.0)]
    fig = image_grid_figure('Supplementary Figure 8 | Outlier-removed spatial niche and MCN sensitivity', 'All panels use biological samples rather than cells as the comparison unit and exclude gxz12 in the primary sensitivity view', items, 2, 3, (17.0, 10.2), COL['teal'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure8_spatial_sensitivity')

def make_supp_9():
    items = [(HUAIAN / 'comparison' / 'figures' / 'Panel_A.png', 'A', 'Cross-object validation design', COL['cyan']), (lambda ax: panel_umap(ax, HUAIAN / 'public_p14' / 'results' / 'Scissor_GSE97804_all22_PublicP14_cell_assignments.csv.gz'), 'B', 'Public P14 reference map', COL['purple']), (lambda ax: panel_umap(ax, HUAIAN / 'huaian' / 'results' / 'Scissor_GSE97804_all22_Huaian_cell_assignments.csv.gz'), 'C', 'Huaian validation map', COL['red']), (HUAIAN / 'comparison' / 'figures' / 'Panel_E.png', 'D', 'Broad cell-type concordance', COL['navy']), (HUAIAN / 'comparison' / 'figures' / 'Panel_F.png', 'E', 'Independent group validation', COL['gold']), (panel_huaian_program, 'F', 'Program shifts', COL['teal'])]
    fig = image_grid_figure('Supplementary Figure 9 | Huaian self-generated dataset validation', 'The Huaian model is preserved unchanged and interpreted as directional support because it contains one sample per group', items, 2, 3, (17.0, 10.2), COL['cyan'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure9_Huaian_validation')

def make_supp_10():
    names = [('FigA_study_landscape.png', 'A', 'Study landscape'), ('FigB_cross_species_forest.png', 'B', 'Cross-species forest'), ('FigC_cross_tissue_heatmap.png', 'C', 'Cross-tissue heatmap'), ('FigD_protein_evidence.png', 'D', 'Protein evidence'), ('FigE_metabolite_direction_heatmap.png', 'E', 'Metabolite directions'), ('FigF_candidate_mechanistic_network.png', 'F', 'Mechanistic network'), ('FigG_candidate_evidence_matrix.png', 'G', 'Evidence matrix'), ('FigH_prior_program_and_cellchat_context.png', 'H', 'Program and CellChat context')]
    items = [(CROSS / 'figures' / f, lab, title, NATURE[i % len(NATURE)], 0.12 if f.startswith('FigH') else 0.075) for i, (f, lab, title) in enumerate(names)]
    fig = image_grid_figure('Supplementary Figure 10 | Cross-species, cross-tissue and cross-omics validation', 'Human blood and airway datasets provide supportive external evidence but do not substitute for lung case-control spatial data', items, 2, 4, (18.0, 8.0), COL['navy'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure10_cross_omics')

def make_supp_11():
    names = [('C_top_perturbed_genes_by_target.png', 'A', 'Top perturbed genes'), ('D_virtual_KO_disease_alignment.png', 'B', 'KO-disease alignment'), ('E_Trf_KO_vs_hyperoxia_scatter.png', 'C', 'Trf KO versus hyperoxia'), ('KO_shift_program_heatmap.png', 'D', 'KO program shifts'), ('linearized_OE_shift_program_heatmap.png', 'E', 'OE program shifts')]
    items = [(CAND / 'Figure4_virtual_perturbation' / f, lab, title, NATURE[i % len(NATURE)]) for i, (f, lab, title) in enumerate(names)]
    items.append((CAND / 'Figure5_integrated_TF_mechanism' / 'F_candidate_CellChat_spatial_program_links.png', 'F', 'Target-network-spatial links', COL['teal']))
    fig = image_grid_figure('Supplementary Figure 11 | Complete virtual perturbation analysis', 'Network perturbation predicts directionality but does not by itself establish causal treatment effects', items, 2, 3, (17.0, 10.2), COL['red'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure11_virtual_perturbation')

def make_supp_12():
    p = VS / 'figures' / 'Figure_VS_MD5ns_integrated' / 'panels'
    names = [(f'Panel_{x}_{suffix}.png', x, title) for x, suffix, title in [('A', 'workflow', 'Workflow'), ('B', 'score_violin', 'Score distributions'), ('C', 'affinity_QED', 'Affinity-QED'), ('D', 'structures', 'Complexes'), ('E', 'contacts', 'Contacts'), ('F', 'evidence', 'Evidence'), ('G', 'protein_RMSD', 'Protein RMSD'), ('H', 'ligand_RMSD', 'Ligand RMSD'), ('I', 'RMSF', 'RMSF'), ('J', 'hotspot_occupancy', 'Hotspots'), ('K', 'contact_dynamics', 'Contact dynamics'), ('L', 'energy_or_summary', 'Summary')]]
    items = [(p / f, lab, title, NATURE[i % len(NATURE)]) for i, (f, lab, title) in enumerate(names)]
    fig = image_grid_figure('Supplementary Figure 12 | ICAM1/FTH1 virtual screening and 5-ns MD quality control', 'Docking and short MD support binding plausibility only; functional activity remains to be tested', items, 3, 4, (18.0, 11.0), COL['purple'])
    return save_bundle(fig, SUPP, 'Supplementary_Figure12_virtual_screening_MD')
LEGENDS = {'Main Figure 1': 'A, analysis framework. B, sample balance across eight contrasts. C, PCA after phenotype-preserving ComBat correction. D, leave-one-cohort-out performance. E, combined differential-expression landscape. F-G, cross-species and orthogonal candidate evidence. H, working model.', 'Main Figure 2': 'A-C, whole-atlas Scissor map, complete selected fractions and enrichment effects. D, myeloid-state specificity. E-F, epithelial-restricted mapping. G, same-cell concordance between candidate spaces. H, program-level comparison with the unchanged Huaian analysis.', 'Main Figure 3': 'Refined epithelial states, sample-level abundance, trajectories, regulatory activity and communication are integrated with the new 13-state Scissor profile to support a stress-primed pre-DATP bottleneck.', 'Main Figure 4': 'Myeloid subclusters, composition, trajectories, regulatory programs, communication and spatial context show that the disease phenotype is concentrated in activated alveolar and SPP1+ macrophages.', 'Main Figure 5': 'Fibroblast-state remodeling is contrasted with Scissor-negative vascular and smooth-muscle homeostasis to define fibrovascular uncoupling.', 'Main Figure 6': 'Mouse global niches, spatial programs and target-cell microenvironments are combined with human BPD localization to resolve a multiscale pathological niche.', 'Main Figure 7': 'Cross-species, cell-state, spatial and virtual perturbation evidence converge on iron-handling and inflammatory-adhesion intervention nodes.', 'Optional Figure 8': 'Exploratory ICAM1/FTH1 screening and short MD. This figure should remain supplementary until target engagement and functional rescue are available.'}

def copy_source_data():
    files = [SCISSOR / 'bulk_qc' / 'tables' / 'multicohort_manifest.csv', SCISSOR / 'bulk_qc' / 'tables' / 'bulk_PCA_after_correction.csv', SCISSOR / 'bulk_qc' / 'tables' / 'leave_one_cohort_out_signature_validation.csv', SCISSOR / 'bulk_qc' / 'tables' / 'cohort_logFC_spearman_matrix.csv', SCISSOR / 'bulk_qc' / 'tables' / 'GSE228125_GEO_vs_internal_label_audit.csv', SCISSOR / 'bulk_qc' / 'tables' / 'multicohort_corrected_case_vs_control_DE.csv', SCISSOR / 'comparison' / 'tables' / 'new_full_complete_status_tables.csv', SCISSOR / 'comparison' / 'tables' / 'new_full_complete_enrichment.csv', SCISSOR / 'comparison' / 'tables' / 'new_full_myeloid_v2_status.csv', SCISSOR / 'comparison' / 'tables' / 'new_full_myeloid_reviewed_status.csv', SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_status_tables.csv', SCISSOR / 'comparison' / 'tables' / 'new_epithelial_complete_enrichment.csv', SCISSOR / 'comparison' / 'tables' / 'full_vs_epithelial_same_cell_confusion.csv', SCISSOR / 'comparison' / 'tables' / 'old_vs_new_by_all_20_celltypes.csv', SCISSOR / 'comparison' / 'tables' / 'old_GSE97804_vs_new_multicohort_confusion.csv', HUAIAN / 'comparison' / 'results' / 'program_shift_ScissorPos_minus_ScissorNeg.csv', OLD / 'results' / 'Scissor_KL26_sensitivity_stability.csv', CROSS / 'tables' / 'priority_candidates_for_validation.csv', CROSS / 'tables' / 'cross_tissue_evidence_long.csv', CAND / 'tables' / 'integrated_candidate_prioritization.csv', CAND / 'tables' / 'virtual_perturbation_disease_alignment.csv', CAND / 'tables' / 'virtual_perturbation_program_shifts.csv']
    manifest = []
    for i, src in enumerate(files, start=1):
        if src.exists():
            dst = SOURCE / f'S{i:02d}_{src.name}'
            shutil.copy2(src, dst)
            manifest.append({'source_file': str(src), 'delivered_file': dst.name, 'bytes': dst.stat().st_size})
    pd.DataFrame(manifest).to_csv(SOURCE / 'SOURCE_DATA_MANIFEST.csv', index=False)

def write_docs(created):
    manifest_rows = []
    for group, paths in created.items():
        for pdf, png, tif in paths:
            manifest_rows.append({'group': group, 'pdf': pdf.name, 'png': png.name, 'tiff': tif.name})
    pd.DataFrame(manifest_rows).to_csv(OUT / 'FIGURE_FILE_MANIFEST.csv', index=False)
    lines = ['# Submission figure legends and use notes', '', '## Main figures', '']
    for key, txt in LEGENDS.items():
        lines.extend([f'### {key}', '', txt, ''])
    lines.extend(['## Supplementary figure mapping', '', '- Supplementary Figure 1: atlas QC and annotation.', '- Supplementary Figure 2: multi-cohort bulk harmonization, LOCO and label audit.', '- Supplementary Figure 3: complete untruncated Scissor diagnostics.', '- Supplementary Figure 4: legacy-model and KL26 sensitivity.', '- Supplementary Figure 5: complete epithelial analysis.', '- Supplementary Figure 6: complete myeloid analysis.', '- Supplementary Figure 7: complete CellChat networks.', '- Supplementary Figure 8: outlier-removed spatial sensitivity and MCNs.', '- Supplementary Figure 9: unchanged Huaian validation.', '- Supplementary Figure 10: cross-omics validation.', '- Supplementary Figure 11: virtual perturbation.', '- Supplementary Figure 12: virtual screening and 5-ns MD QC.', '', '## Statistical interpretation', '', 'Scissor identifies cells associated with an external bulk phenotype and does not prove causality. Cell-level Fisher enrichment is descriptive; sample-level analyses define biological replication. Human Xenium data lack healthy controls and support localization rather than case-control inference. Docking and short MD support binding plausibility only.'])
    (OUT / 'FIGURE_LEGENDS_AND_USE_NOTES.md').write_text('\n'.join(lines), encoding='utf-8')
    readme = '# BPD submission figure package\n\nThis package contains seven primary figures, one explicitly optional exploratory Figure 8, and twelve supplementary figures. Every figure is supplied as PDF, 450-dpi PNG and LZW-compressed TIFF. The color system is consistent across figures: hyperoxia/BPD and Scissor+ use warm red, room air and Scissor- use blue, macrophage/spatial modules use teal, and regulatory/target layers use purple or gold.\n\nThe new multi-cohort Scissor result replaces the previous GSE97804-only public P14 map in the primary figures. The unchanged Huaian analysis is retained as Supplementary Figure 9 and as a program-level validation panel in Main Figure 2.\n\nOptional Figure 8 should not be promoted to a primary mechanistic conclusion until target engagement and functional rescue are available.\n'
    (OUT / 'README.md').write_text(readme, encoding='utf-8')

def main():
    created = {'main': [], 'supplementary': []}
    makers_main = [make_main_figure_1, make_main_figure_2, make_main_figure_3, make_main_figure_4, make_main_figure_5, make_main_figure_6, make_main_figure_7, make_optional_figure_8]
    makers_supp = [make_supp_1, make_supp_2, make_supp_3, make_supp_4, make_supp_5, make_supp_6, make_supp_7, make_supp_8, make_supp_9, make_supp_10, make_supp_11, make_supp_12]
    for fn in makers_main:
        print(f'Building {fn.__name__}', flush=True)
        created['main'].append(fn())
    for fn in makers_supp:
        print(f'Building {fn.__name__}', flush=True)
        created['supplementary'].append(fn())
    copy_source_data()
    write_docs(created)
    print(f'Created {sum((len(v) for v in created.values()))} PDF figure bundles in {OUT}', flush=True)
if __name__ == '__main__':
    main()
