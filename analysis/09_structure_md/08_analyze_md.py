# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
        # 1FHA starts at author residue 5; tleap repair renumbered the two
        # reported S31/S59 hotspots to sequential residues 27/55.
    # time, Coul-SR, LJ-SR; total is an interaction-energy proxy, not free energy.
    # Prefer the exact TPR used for the longest available production stage.
    # ACPYPE/GROMACS writes the ligand molecule type as LIG in the index but
    # the TPR residue name as UNL. Accept both and keep a topology-agnostic
    # fallback for future systems.

"""Analyse protein-ligand trajectories and draw publication-ready summaries."""
from __future__ import annotations
import argparse
import json
import math
import os
import subprocess
from pathlib import Path
import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import distance_array
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from md_pbc_utils import reconstruct_complex
SYSTEMS = {'ICAM1_326782': {'label': 'ICAM1–326782', 'hotspots': [29, 30, 34, 38, 39, 41, 64, 66, 68, 73, 75], 'key': [34, 38, 64], 'color': '#2468B4'}, 'FTH1_26500': {'label': 'FTH1–26500', 'hotspots': [17, 18, 22, 25, 77, 82, 85, 106], 'key': [18, 22, 25, 85, 106], 'color': '#D94841'}, 'FTH1_3HAA': {'label': 'FTH1–3-HAA', 'hotspots': [27, 55], 'key': [27, 55], 'color': '#2A9D6F'}}

def kabsch_fit(mobile, reference):
    """Return transformed mobile coordinates and transform all atoms in-place."""
    mob_c = mobile.center_of_geometry()
    ref_c = reference.center_of_geometry()
    rot, _ = align.rotation_matrix(mobile.positions - mob_c, reference.positions - ref_c)
    return (mob_c, ref_c, rot)

def run_energy(work: Path):
    out = work / 'interaction_energy.xvg'
    inp = 'Coul-SR:Protein-LIG\nLJ-SR:Protein-LIG\n0\n'
    try:
        gmx = os.environ.get('GMX_BIN', 'gmx')
        subprocess.run([gmx, 'energy', '-f', 'md.edr', '-o', out.name], cwd=work, input=inp, text=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    except Exception as exc:
        print(f'Energy extraction skipped for {work.name}: {exc}')
        return None
    rows = []
    for line in out.read_text().splitlines():
        if line.startswith(('#', '@')) or not line.strip():
            continue
        vals = [float(x) for x in line.split()]
        rows.append(vals)
    if not rows:
        return None
    a = np.asarray(rows)
    if np.max(np.abs(a[:, 1:])) < 1e-06:
        print('Invalid all-zero interaction-energy groups: excluded', work.name)
        return None
    return pd.DataFrame({'time_ps': a[:, 0], 'coul_sr': a[:, 1], 'lj_sr': a[:, 2], 'interaction': a[:, 1] + a[:, 2]})

def analyse_one(work: Path, info: dict):
    top = work / 'md100.tpr'
    if not top.exists():
        top = work / 'md5.tpr'
    if not top.exists():
        top = work / 'md.tpr'
    traj = work / 'md_center.xtc'
    if not traj.exists():
        traj = work / 'md.xtc'
    u = mda.Universe(str(top), str(traj))
    protein = u.select_atoms('protein')
    protein_heavy = u.select_atoms('protein and not name H*')
    backbone = u.select_atoms('protein and backbone')
    ca = u.select_atoms('protein and name CA')
    ligand = u.select_atoms('resname LIG UNL and not name H*')
    if not len(ligand):
        ligand = u.select_atoms('not protein and not resname SOL NA CL and not name H*')
    if not len(ligand):
        raise ValueError(f'No ligand atoms were identified in {top}')
    polar_pro = protein.select_atoms('name N* O* S*')
    polar_lig = ligand.select_atoms('name N* O* S*')
    hotspot_groups = {r: u.select_atoms(f'protein and resid {r}') for r in info['hotspots']}
    u.trajectory[0]
    reconstruct_complex(u)
    ref_backbone = backbone.positions.copy()
    ref_ligand = ligand.positions.copy()
    ref_ca = ca.positions.copy()
    sum_ca = np.zeros_like(ref_ca, dtype=float)
    sumsq_ca = np.zeros_like(ref_ca, dtype=float)
    records, hotspot_rows = ([], [])
    frame_stride = max(1, math.ceil(len(u.trajectory) / 1001))
    for ts in u.trajectory[::frame_stride]:
        reconstruct_complex(u)
        mob_center = backbone.center_of_geometry()
        ref_center = ref_backbone.mean(axis=0)
        rot, _ = align.rotation_matrix(backbone.positions - mob_center, ref_backbone - ref_center)
        u.atoms.translate(-mob_center)
        u.atoms.rotate(rot)
        u.atoms.translate(ref_center)
        bb_rmsd = math.sqrt(np.mean(np.sum((backbone.positions - ref_backbone) ** 2, axis=1))) / 10
        lig_rmsd = math.sqrt(np.mean(np.sum((ligand.positions - ref_ligand) ** 2, axis=1))) / 10
        rg = protein.radius_of_gyration() / 10
        if len(polar_pro) and len(polar_lig):
            pdist = distance_array(polar_pro.positions, polar_lig.positions, box=None)
            polar_contacts = int(np.sum(np.min(pdist, axis=0) <= 3.5))
        else:
            polar_contacts = 0
        all_dist = distance_array(protein_heavy.positions, ligand.positions, box=None)
        contact_count = int(np.sum(np.min(all_dist, axis=0) <= 4.0))
        hs = {}
        for resid, atoms in hotspot_groups.items():
            if len(atoms):
                d = float(distance_array(atoms.positions, ligand.positions).min()) / 10
            else:
                d = np.nan
            hs[resid] = d
            hotspot_rows.append({'time_ns': ts.time / 1000, 'resid': resid, 'min_distance_nm': d, 'contact': d <= 0.45})
        records.append({'time_ns': ts.time / 1000, 'backbone_rmsd_nm': bb_rmsd, 'minimum_protein_ligand_distance_nm': float(all_dist.min() / 10), 'ligand_centroid_displacement_nm': float(np.linalg.norm(ligand.positions.mean(axis=0) - ref_ligand.mean(axis=0)) / 10), 'ligand_rmsd_nm': lig_rmsd, 'protein_rg_nm': rg, 'polar_contacts': polar_contacts, 'ligand_heavy_atoms_in_contact': contact_count, 'key_hotspots_retained': sum((hs.get(r, 99) <= 0.45 for r in info['key']))})
        sum_ca += ca.positions
        sumsq_ca += ca.positions * ca.positions
    df = pd.DataFrame(records)
    hdf = pd.DataFrame(hotspot_rows)
    n = len(df)
    mean = sum_ca / n
    var = np.maximum(sumsq_ca / n - mean * mean, 0)
    rmsf = np.sqrt(var.sum(axis=1)) / 10
    rdf = pd.DataFrame({'resid': ca.resids, 'resname': ca.resnames, 'rmsf_nm': rmsf})
    edf = run_energy(work)
    if edf is not None:
        edf.to_csv(work / 'interaction_energy.csv', index=False)
    df.to_csv(work / 'trajectory_metrics.csv', index=False)
    hdf.to_csv(work / 'hotspot_contacts.csv', index=False)
    rdf.to_csv(work / 'protein_ca_rmsf.csv', index=False)
    last = df[df.time_ns >= max(df.time_ns.max() - 2, 0)]
    last20 = df[df.time_ns >= max(df.time_ns.max() - 20, 0)]
    post20 = df[df.time_ns >= min(20, df.time_ns.max())]
    occ = (hdf.groupby('resid').contact.mean() * 100).round(1).to_dict()
    summary = {'system': work.name, 'frames': n, 'duration_ns': float(df.time_ns.max()), 'analysis_frame_stride': frame_stride, 'last_2ns_backbone_rmsd_mean_nm': float(last.backbone_rmsd_nm.mean()), 'last_2ns_ligand_rmsd_mean_nm': float(last.ligand_rmsd_nm.mean()), 'last_2ns_rg_mean_nm': float(last.protein_rg_nm.mean()), 'last_2ns_polar_contacts_mean': float(last.polar_contacts.mean()), 'last_2ns_key_hotspots_mean': float(last.key_hotspots_retained.mean()), 'hotspot_contact_occupancy_percent': {str(k): v for k, v in occ.items()}}
    if df.time_ns.max() >= 20:
        summary.update({'last_20ns_backbone_rmsd_mean_nm': float(last20.backbone_rmsd_nm.mean()), 'last_20ns_backbone_rmsd_sd_nm': float(last20.backbone_rmsd_nm.std()), 'last_20ns_ligand_rmsd_mean_nm': float(last20.ligand_rmsd_nm.mean()), 'last_20ns_ligand_rmsd_sd_nm': float(last20.ligand_rmsd_nm.std()), 'post_20ns_backbone_rmsd_mean_nm': float(post20.backbone_rmsd_nm.mean()), 'post_20ns_ligand_rmsd_mean_nm': float(post20.ligand_rmsd_nm.mean()), 'post_20ns_mean_polar_contacts': float(post20.polar_contacts.mean()), 'post_20ns_mean_heavy_atom_contacts': float(post20.ligand_heavy_atoms_in_contact.mean())})
    if edf is not None:
        tail = edf[edf.time_ps >= max(edf.time_ps.max() - 2000, 0)]
        summary['last_2ns_interaction_energy_mean_kj_mol'] = float(tail.interaction.mean())
        summary['last_2ns_interaction_energy_sd_kj_mol'] = float(tail.interaction.std())
        if edf.time_ps.max() >= 20000:
            tail20 = edf[edf.time_ps >= max(edf.time_ps.max() - 20000, 0)]
            summary['last_20ns_interaction_energy_mean_kj_mol'] = float(tail20.interaction.mean())
            summary['last_20ns_interaction_energy_sd_kj_mol'] = float(tail20.interaction.std())
    (work / 'md_summary.json').write_text(json.dumps(summary, indent=2))
    return (df, hdf, rdf, edf, summary)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--md-root', required=True)
    args = ap.parse_args()
    root = Path(args.md_root)
    results = {}
    summaries = []
    for name, info in SYSTEMS.items():
        work = root / name
        if not (work / 'md.xtc').exists():
            print('Missing completed trajectory:', work)
            continue
        results[name] = analyse_one(work, info)
        summaries.append(results[name][-1])
    if not results:
        raise SystemExit('No complete trajectories')
    (root / 'analysis').mkdir(exist_ok=True)
    pd.DataFrame(summaries).to_json(root / 'analysis' / 'md_summary_all.json', orient='records', indent=2)
    sns.set_theme(style='whitegrid', font_scale=1.0)
    fig, axes = plt.subplots(len(results), 5, figsize=(17, 3.8 * len(results)), constrained_layout=True)
    if len(results) == 1:
        axes = axes[np.newaxis, :]
    for row, (name, (df, hdf, rdf, edf, summary)) in enumerate(results.items()):
        info = SYSTEMS[name]
        c = info['color']
        ax = axes[row, 0]
        ax.plot(df.time_ns, df.backbone_rmsd_nm, color='#555555', lw=1.2, label='Protein')
        ax.plot(df.time_ns, df.ligand_rmsd_nm, color=c, lw=1.2, label='Ligand')
        ax.set(xlabel='Time (ns)', ylabel='RMSD (nm)', title=info['label'] + ' stability')
        ax.legend(frameon=False, fontsize=8)
        ax = axes[row, 1]
        ax.plot(rdf.resid, rdf.rmsf_nm, color=c, lw=1.2)
        for r in info['key']:
            ax.axvline(r, color='#222222', lw=0.55, alpha=0.35)
        ax.set(xlabel='Residue', ylabel='Cα RMSF (nm)', title='Protein flexibility')
        ax = axes[row, 2]
        ax.plot(df.time_ns, df.polar_contacts, color=c, lw=1)
        ax.fill_between(df.time_ns, 0, df.polar_contacts, color=c, alpha=0.16)
        ax.set(xlabel='Time (ns)', ylabel='Polar-contact count', title='Protein–ligand polar contacts')
        ax = axes[row, 3]
        occ = hdf.groupby('resid').contact.mean().mul(100).reset_index()
        sns.barplot(data=occ, x='resid', y='contact', color=c, ax=ax)
        ax.axhline(50, color='#555555', ls='--', lw=0.8)
        ax.set(xlabel='Interface residue', ylabel='Contact occupancy (%)', title='Hotspot retention', ylim=(0, 105))
        ax = axes[row, 4]
        if edf is not None:
            ax.plot(edf.time_ps / 1000, edf.interaction, color=c, lw=0.9)
            ax.axhline(edf.interaction.mean(), color='#222222', ls='--', lw=0.8)
            ax.set(xlabel='Time (ns)', ylabel='Coul-SR + LJ-SR (kJ/mol)', title='Interaction-energy proxy')
        else:
            ax.plot(df.time_ns, df.protein_rg_nm, color=c, lw=1)
            ax.set(xlabel='Time (ns)', ylabel='Rg (nm)', title='Protein compactness')
    fig.suptitle('Molecular-dynamics validation of selected docking complexes', fontsize=17, fontweight='bold')
    for ext in ('png', 'pdf'):
        fig.savefig(root / 'analysis' / f'Figure_MD_validation.{ext}', dpi=320, bbox_inches='tight')
    plt.close(fig)
    print(json.dumps(summaries, indent=2))
if __name__ == '__main__':
    main()
