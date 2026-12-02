# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Failed Vina jobs use positive sentinel values; they are not docking scores.

"""Contact-aware ranking, publication figures, ligand depictions, and a concise report."""
from __future__ import annotations
import argparse
import csv
import gzip
import json
import math
import textwrap
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import Draw
SCREENS = {'ICAM1_LFA1': {'hotspots': [29, 30, 34, 38, 39, 41, 64, 66, 68, 73, 75], 'color': '#0072B2'}, 'FTH1_NCOA4': {'hotspots': [22, 23, 27, 30, 82, 87, 90, 111], 'color': '#D55E00'}, 'FTH1_3HAA': {'hotspots': [31, 59], 'color': '#009E73'}}
ATOM_COLORS = {'C': '#555555', 'N': '#0072B2', 'O': '#D55E00', 'S': '#E69F00', 'F': '#56B4E9', 'CL': '#009E73', 'BR': '#CC79A7'}

def read_jsonl(path):
    with gzip.open(path, 'rt') as handle:
        return [json.loads(x) for x in handle if x.strip()]

def receptor_atoms(path):
    structure = PDBParser(QUIET=True).get_structure('r', str(path))
    rows = []
    for residue in next(structure.get_models()).get_residues():
        if residue.id[0] != ' ':
            continue
        for atom in residue:
            if atom.element != 'H':
                rows.append((atom.coord.astype(float), residue.id[1], residue.resname, atom.element.upper()))
    return rows

def ligand_atoms(pdbqt):
    rows = []
    for line in pdbqt.splitlines():
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        try:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            atype = line.split()[-1].upper()
            element = 'CL' if atype.startswith('CL') else 'BR' if atype.startswith('BR') else atype[0]
            rows.append((xyz, element))
        except Exception:
            pass
    return rows

def pose_contacts(pose, rec, hotspots):
    lig = ligand_atoms(pose)
    if not lig:
        return {'hotspot_coverage': 0.0, 'hotspot_contacts': '', 'all_contacts': '', 'hbond_like': 0}
    lxyz = np.vstack([x[0] for x in lig])
    rxyz = np.vstack([x[0] for x in rec])
    distances = np.sqrt(((lxyz[:, None, :] - rxyz[None, :, :]) ** 2).sum(axis=2))
    contacts = {}
    for j, (_, resid, resname, _) in enumerate(rec):
        contacts[resid, resname] = min(contacts.get((resid, resname), 1000000000.0), float(distances[:, j].min()))
    close = sorted(((k, v) for k, v in contacts.items() if v <= 4.5))
    hit_hot = sorted((r for r in hotspots if any((k[0] == r and v <= 4.5 for k, v in contacts.items()))))
    polar_l = [i for i, (_, e) in enumerate(lig) if e in {'N', 'O', 'S'}]
    polar_r = [j for j, (_, _, _, e) in enumerate(rec) if e in {'N', 'O', 'S'}]
    hbond_like = int((distances[np.ix_(polar_l, polar_r)] <= 3.5).sum()) if polar_l and polar_r else 0
    return {'hotspot_coverage': len(hit_hot) / max(len(hotspots), 1), 'hotspot_contacts': ';'.join(map(str, hit_hot)), 'all_contacts': ';'.join((f'{name}{num}:{dist:.1f}' for (num, name), dist in close)), 'hbond_like': hbond_like}

def minmax(series):
    s = pd.to_numeric(series, errors='coerce')
    lo, hi = (s.min(), s.max())
    return (s - lo) / (hi - lo) if hi > lo else pd.Series(np.ones(len(s)) * 0.5, index=s.index)

def rank_screen(name, rows, receptor_pdb):
    rec = receptor_atoms(receptor_pdb)
    enriched = []
    for row in rows:
        row.update(pose_contacts(row.get('pose_pdbqt', ''), rec, SCREENS[name]['hotspots']))
        enriched.append(row)
    df = pd.DataFrame(enriched)
    df['affinity_norm'] = 1 - minmax(df['score'])
    df['le_norm'] = minmax(df['ligand_efficiency'])
    df['composite'] = 0.55 * df['affinity_norm'] + 0.2 * df['le_norm'] + 0.15 * df['hotspot_coverage'] + 0.1 * pd.to_numeric(df['qed'])
    df = df.sort_values(['composite', 'score'], ascending=[False, True]).reset_index(drop=True)
    df.insert(0, 'rank', np.arange(1, len(df) + 1))
    df.insert(1, 'screen', name)
    return df

def save_pose_files(screen, df, out_dir):
    screen_dir = out_dir / screen
    screen_dir.mkdir(parents=True, exist_ok=True)
    for _, row in df.head(20).iterrows():
        safe_id = ''.join((c if c.isalnum() or c in '_-' else '_' for c in str(row['compound_id'])))
        path = screen_dir / f"rank{int(row['rank']):02d}_{safe_id}.pdbqt"
        path.write_text(row.get('pose_pdbqt', ''))

def ligand_grid(screen, df, out_path):
    mols, legends = ([], [])
    for _, row in df.head(8).iterrows():
        mol = Chem.MolFromSmiles(row['smiles'])
        if mol:
            mols.append(mol)
            legends.append(f"#{int(row['rank'])} {row['compound_id']}\n{row['score']:.1f} kcal/mol")
    image = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(420, 300), legends=legends, useSVG=False)
    image.save(out_path)

def make_overview(stage1, ranked, out_dir, prefilter_summary):
    sns.set_theme(style='whitegrid', context='talk')
    colors = {k: v['color'] for k, v in SCREENS.items()}
    fig = plt.figure(figsize=(18, 13), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    ax = fig.add_subplot(gs[0, 0])
    ax.axis('off')
    boxes = [(0.05, 0.8, 'Local library\n1,648,198'), (0.05, 0.6, 'Drug-like & in-stock\nPAINS/BRENK clean'), (0.05, 0.4, 'Scaffold-diverse\n12,000/target'), (0.05, 0.2, 'Hierarchical Vina screen\n3,000/site'), (0.05, 0.0, 'High-exhaustiveness redock\nTop 200/site + contacts')]
    for i, (x, y, label) in enumerate(boxes):
        ax.text(x + 0.42, y + 0.07, label, ha='center', va='center', fontsize=15, weight='bold', bbox=dict(boxstyle='round,pad=.5', fc='#EAF2F8', ec='#2C3E50', lw=1.5))
        if i < len(boxes) - 1:
            ax.annotate('', xy=(x + 0.42, y - 0.01), xytext=(x + 0.42, y + 0.01), arrowprops=dict(arrowstyle='-|>', color='#2C3E50', lw=2))
    ax.set_title('A  Screening design', loc='left', weight='bold')
    ax = fig.add_subplot(gs[0, 1])
    score_df = pd.concat([df.assign(screen=k) for k, df in stage1.items()], ignore_index=True)
    score_df['score'] = pd.to_numeric(score_df['score'], errors='coerce')
    score_df = score_df[score_df['score'].between(-20, 0)].copy()
    sns.violinplot(data=score_df, x='screen', y='score', hue='screen', palette=colors, inner='quart', cut=0, legend=False, ax=ax)
    ax.set_ylabel('Vina score (kcal/mol)')
    ax.set_xlabel('')
    ax.tick_params(axis='x', rotation=20)
    ax.set_title('B  Primary-screen score distributions', loc='left', weight='bold')
    ax = fig.add_subplot(gs[0, 2])
    top = pd.concat([df.head(10) for df in ranked.values()], ignore_index=True)
    sns.scatterplot(data=top, x='score', y='ligand_efficiency', hue='screen', size='hotspot_coverage', sizes=(70, 300), palette=colors, alpha=0.85, ax=ax)
    ax.set_xlabel('Redock score (kcal/mol)')
    ax.set_ylabel('Ligand efficiency')
    ax.set_title('C  Affinity, efficiency and hotspot coverage', loc='left', weight='bold')
    sns.move_legend(ax, 'upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9, title_fontsize=9)
    ax = fig.add_subplot(gs[1, 0])
    top5 = pd.concat([df.head(5) for df in ranked.values()], ignore_index=True)
    labels = [f'{s}: {i}' for s, i in zip(top5.screen, top5.compound_id)]
    order = np.argsort(top5.composite.values)
    ax.hlines(np.arange(len(top5)), 0, top5.composite.values[order], color='#BFC9CA')
    ax.scatter(top5.composite.values[order], np.arange(len(top5)), c=[colors[s] for s in top5.screen.values[order]], s=95)
    ax.set_yticks(np.arange(len(top5)), [labels[i] for i in order], fontsize=9)
    ax.set_xlabel('Contact-aware composite rank score')
    ax.set_xlim(0, 1.02)
    ax.set_title('D  Prioritized candidates', loc='left', weight='bold')
    ax = fig.add_subplot(gs[1, 1])
    contact = top5.pivot_table(index=['screen', 'compound_id'], values='hotspot_coverage', aggfunc='first')
    sns.heatmap(contact, cmap='YlOrRd', vmin=0, vmax=1, annot=True, fmt='.2f', cbar_kws={'label': 'Coverage'}, ax=ax)
    ax.set_ylabel('')
    ax.set_xlabel('')
    ax.set_title('E  Interface-hotspot coverage', loc='left', weight='bold')
    ax = fig.add_subplot(gs[1, 2])
    radar = top5.copy()
    vals = radar.groupby('screen')[['qed', 'hotspot_coverage', 'affinity_norm', 'le_norm']].mean()
    vals.plot(kind='bar', color=['#56B4E9', '#E69F00', '#0072B2', '#009E73'], ax=ax)
    ax.set_ylim(0, 1)
    ax.set_ylabel('Normalized value')
    ax.set_xlabel('')
    ax.tick_params(axis='x', rotation=20)
    ax.legend(frameon=False, fontsize=10)
    ax.set_title('F  Mean profile of top five hits', loc='left', weight='bold')
    fig.suptitle('ICAM1 and FTH1 structure-guided virtual screening', fontsize=24, weight='bold')
    fig.savefig(out_dir / 'Figure_VirtualScreening_Overview.png', dpi=320, bbox_inches='tight')
    fig.savefig(out_dir / 'Figure_VirtualScreening_Overview.pdf', bbox_inches='tight')
    plt.close(fig)

def make_target_figure(target, screens, ranked, out_dir):
    frames = [ranked[s].head(12) for s in screens]
    df = pd.concat(frames, ignore_index=True)
    color = '#0072B2' if target == 'ICAM1' else '#D55E00'
    fig, axes = plt.subplots(2, 2, figsize=(16, 12), constrained_layout=True)
    ax = axes[0, 0]
    plot_df = df.sort_values('composite').tail(15)
    ax.hlines(np.arange(len(plot_df)), 0, plot_df.composite, color='#D5D8DC', lw=2)
    ax.scatter(plot_df.composite, np.arange(len(plot_df)), c=color, s=110)
    ax.set_yticks(np.arange(len(plot_df)), plot_df.compound_id, fontsize=9)
    ax.set_xlim(0, 1.02)
    ax.set_title('A  Contact-aware candidate ranking', loc='left', weight='bold')
    ax.set_xlabel('Composite score')
    ax = axes[0, 1]
    sns.scatterplot(data=df, x='mw', y='clogp', hue='screen', size='qed', sizes=(70, 260), ax=ax)
    ax.axvspan(200, 500, color='#E8F8F5', alpha=0.35)
    ax.set_title('B  Chemical-space profile', loc='left', weight='bold')
    ax = axes[1, 0]
    contact_cols = sorted(set((SCREENS[s]['hotspots'][i] for s in screens for i in range(len(SCREENS[s]['hotspots'])))))
    matrix = np.zeros((len(df), len(contact_cols)))
    for i, contacts in enumerate(df.hotspot_contacts.fillna('')):
        hits = {int(x) for x in str(contacts).split(';') if x}
        matrix[i, :] = [1 if r in hits else 0 for r in contact_cols]
    sns.heatmap(matrix, cmap=['#F5F5F5', color], cbar=False, ax=ax, xticklabels=contact_cols, yticklabels=[x for x in df.compound_id])
    ax.set_xlabel('Target hotspot residue')
    ax.set_ylabel('')
    ax.set_title('C  Residue-contact fingerprint', loc='left', weight='bold')
    ax = axes[1, 1]
    metric = df[['compound_id', 'affinity_norm', 'le_norm', 'hotspot_coverage', 'qed']].set_index('compound_id')
    sns.heatmap(metric, cmap='viridis', vmin=0, vmax=1, ax=ax, cbar_kws={'label': 'Normalized'})
    ax.set_ylabel('')
    ax.set_title('D  Multi-criterion evidence matrix', loc='left', weight='bold')
    fig.suptitle(f'{target} prioritized virtual-screening hits', fontsize=23, weight='bold')
    fig.savefig(out_dir / f'Figure_{target}_VirtualScreening.png', dpi=320, bbox_inches='tight')
    fig.savefig(out_dir / f'Figure_{target}_VirtualScreening.pdf', bbox_inches='tight')
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    args = ap.parse_args()
    root = Path(args.root)
    docking = root / 'docking'
    figures = root / 'figures'
    tables = root / 'tables'
    figures.mkdir(exist_ok=True)
    tables.mkdir(exist_ok=True)
    pose_dir = docking / 'top_poses'
    pose_dir.mkdir(exist_ok=True)
    manifest = json.load(open(root / 'structures/prepared/receptor_manifest.json'))
    ranked, stage1 = ({}, {})
    for screen in SCREENS:
        prefix = docking / screen
        redock = read_jsonl(str(prefix) + '.redock_poses.jsonl.gz')
        ranked[screen] = rank_screen(screen, redock, Path(manifest[screen]['receptor_pdb']))
        save_pose_files(screen, ranked[screen], pose_dir)
        ranked[screen].drop(columns=['pose_pdbqt'], errors='ignore').to_csv(tables / f'{screen}_ranked.tsv', sep='\t', index=False)
        ligand_grid(screen, ranked[screen], figures / f'{screen}_top8_structures.png')
        with gzip.open(str(prefix) + '.stage1.tsv.gz', 'rt') as handle:
            stage1[screen] = pd.read_csv(handle, sep='\t')
    combined = pd.concat([x.head(30) for x in ranked.values()], ignore_index=True)
    combined.drop(columns=['pose_pdbqt'], errors='ignore').to_csv(tables / 'prioritized_candidates_top30_per_site.tsv', sep='\t', index=False)
    prefilter_summary = json.load(open(root / 'library_work/prefilter/prefilter_summary.json'))
    make_overview(stage1, ranked, figures, prefilter_summary)
    make_target_figure('ICAM1', ['ICAM1_LFA1'], ranked, figures)
    make_target_figure('FTH1', ['FTH1_NCOA4', 'FTH1_3HAA'], ranked, figures)
    summary = {s: ranked[s].drop(columns=['pose_pdbqt'], errors='ignore').head(10).to_dict('records') for s in SCREENS}
    with open(tables / 'top10_candidates.json', 'w') as handle:
        json.dump(summary, handle, indent=2, default=str)
    print(json.dumps({s: [{'rank': int(r['rank']), 'id': r['compound_id'], 'score': round(float(r['score']), 2), 'coverage': round(float(r['hotspot_coverage']), 2)} for _, r in ranked[s].head(5).iterrows()] for s in SCREENS}, indent=2))
if __name__ == '__main__':
    main()
