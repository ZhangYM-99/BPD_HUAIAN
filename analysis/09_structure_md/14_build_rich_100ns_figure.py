# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Always retain predefined interface residues if present.
    # Write the exact final trajectory frame rather than the last sampled frame.

"""Advanced 100-ns MD analysis, docking-pose rendering and figure assembly.

The script is intentionally single-process and samples at most 800 frames per
trajectory so that finalisation does not monopolise the server.
"""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import Normalize
from mpl_toolkits.mplot3d import Axes3D
import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import distance_array
import numpy as np
import pandas as pd
import seaborn as sns
from md_pbc_utils import reconstruct_complex
SYSTEMS = {'ICAM1_326782': {'label': 'ICAM1–326782', 'target': 'ICAM1', 'color': '#2F6FB0', 'hotspots': [29, 30, 34, 38, 39, 41, 64, 66, 68, 73, 75], 'key': [34, 38, 64]}, 'FTH1_26500': {'label': 'FTH1–26500', 'target': 'FTH1', 'color': '#D6534D', 'hotspots': [17, 18, 22, 25, 77, 82, 85, 106], 'key': [18, 22, 25, 85, 106]}, 'FTH1_3HAA': {'label': 'FTH1–3-HAA control', 'target': 'FTH1', 'color': '#2A9D6F', 'hotspots': [27, 55], 'key': [27, 55]}}

def parse_xvg(path: Path, names: list[str]) -> pd.DataFrame | None:
    if not path.exists() or path.stat().st_size == 0:
        return None
    rows = []
    for line in path.read_text(errors='ignore').splitlines():
        if not line.strip() or line.startswith(('#', '@')):
            continue
        try:
            rows.append([float(x) for x in line.split()])
        except ValueError:
            continue
    if not rows:
        return None
    arr = np.asarray(rows, dtype=float)
    n = min(arr.shape[1], len(names))
    return pd.DataFrame(arr[:, :n], columns=names[:n])

def style_axis(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=0.18, lw=0.55)

def fit_frame(u, backbone, ref_backbone):
    reconstruct_complex(u)
    mob_c = backbone.center_of_geometry()
    ref_c = ref_backbone.mean(axis=0)
    rot, _ = align.rotation_matrix(backbone.positions - mob_c, ref_backbone - ref_c)
    u.atoms.translate(-mob_c)
    u.atoms.rotate(rot)
    u.atoms.translate(ref_c)

def ligand_selection(u):
    ligand = u.select_atoms('resname LIG UNL and not name H*')
    if not len(ligand):
        ligand = u.select_atoms('not protein and not resname SOL NA CL and not name H*')
    if not len(ligand):
        raise ValueError('No ligand atoms identified')
    return ligand

def bond_pairs(ligand):
    index = {int(atom.index): i for i, atom in enumerate(ligand)}
    pairs = []
    try:
        for bond in ligand.bonds:
            a, b = (int(x.index) for x in bond.atoms)
            if a in index and b in index:
                pairs.append((index[a], index[b]))
    except Exception:
        pass
    if not pairs:
        xyz = ligand.positions
        for i in range(len(xyz)):
            for j in range(i + 1, len(xyz)):
                d = np.linalg.norm(xyz[i] - xyz[j])
                if 0.9 <= d <= 1.95:
                    pairs.append((i, j))
    return pairs

def pose_payload(u, protein, ca, ligand, key_resids):
    lig_xyz = ligand.positions.copy()
    ca_xyz = ca.positions.copy()
    mind = distance_array(protein.positions, lig_xyz).min(axis=1)
    near_atoms = protein[mind <= 5.0]
    near_res = near_atoms.residues
    res_rows = []
    for res in near_res:
        atoms = res.atoms
        d = float(distance_array(atoms.positions, lig_xyz).min())
        rep = atoms.select_atoms('name CA')
        pos = rep.positions[0] if len(rep) else atoms.center_of_geometry()
        res_rows.append((int(res.resid), str(res.resname), d, pos.copy()))
    res_rows.sort(key=lambda x: x[2])
    existing = {r[0] for r in res_rows}
    for resid in key_resids:
        if resid in existing:
            continue
        atoms = protein.select_atoms(f'resid {resid}')
        if len(atoms):
            rep = atoms.select_atoms('name CA')
            pos = rep.positions[0] if len(rep) else atoms.center_of_geometry()
            d = float(distance_array(atoms.positions, lig_xyz).min())
            res_rows.append((resid, str(atoms.resnames[0]), d, pos.copy()))
    elements = []
    for atom in ligand:
        elem = getattr(atom, 'element', '') or atom.name[:1]
        elements.append(str(elem).upper())
    return {'ca': ca_xyz, 'ligand': lig_xyz, 'bonds': bond_pairs(ligand), 'elements': elements, 'residues': res_rows}

def analyse_advanced(root: Path, system: str, info: dict):
    work = root / 'md' / system
    out = root / 'md' / 'analysis_100ns' / system
    out.mkdir(parents=True, exist_ok=True)
    top = work / 'md100.tpr'
    traj = work / 'md_center.xtc'
    if not traj.exists():
        traj = work / 'md.xtc'
    u = mda.Universe(str(top), str(traj))
    protein = u.select_atoms('protein')
    backbone = u.select_atoms('protein and backbone')
    ca = u.select_atoms('protein and name CA')
    ligand = ligand_selection(u)
    u.trajectory[0]
    reconstruct_complex(u)
    ref_backbone = backbone.positions.copy()
    fit_frame(u, backbone, ref_backbone)
    initial = pose_payload(u, protein, ca, ligand, info['key'])
    (protein + ligand).write(str(out / 'initial_docking_pose.pdb'))
    nframes = len(u.trajectory)
    stride = max(1, math.ceil(nframes / 800))
    frames, times = ([], [])
    final_payload = initial
    for ts in u.trajectory[::stride]:
        fit_frame(u, backbone, ref_backbone)
        frames.append(ca.positions.copy() / 10.0)
        times.append(float(ts.time / 1000.0))
        final_payload = pose_payload(u, protein, ca, ligand, info['key'])
    u.trajectory[-1]
    fit_frame(u, backbone, ref_backbone)
    final_payload = pose_payload(u, protein, ca, ligand, info['key'])
    (protein + ligand).write(str(out / 'final_100ns_pose.pdb'))
    coords = np.asarray(frames, dtype=np.float32)
    X = coords.reshape(len(coords), -1)
    X -= X.mean(axis=0, keepdims=True)
    _, s, vt = np.linalg.svd(X, full_matrices=False)
    proj = X @ vt[:2].T
    var = s * s
    ratio = var / var.sum()
    pca = pd.DataFrame({'time_ns': times, 'PC1_nm': proj[:, 0], 'PC2_nm': proj[:, 1]})
    pca.to_csv(out / 'pca_projection.csv', index=False)
    dev = coords - coords.mean(axis=0, keepdims=True)
    cov = np.einsum('tix,tjx->ij', dev, dev) / max(len(dev) - 1, 1)
    norm = np.sqrt(np.clip(np.diag(cov), 1e-12, None))
    dccm = np.clip(cov / np.outer(norm, norm), -1, 1)
    pd.DataFrame(dccm, index=ca.resids, columns=ca.resids).to_csv(out / 'ca_dccm.csv')
    H, xe, ye = np.histogram2d(proj[:, 0], proj[:, 1], bins=36)
    prob = (H + 0.25) / (H.sum() + 0.25 * H.size)
    fel = -0.008314462618 * 300.0 * np.log(prob)
    fel -= fel.min()
    np.savez_compressed(out / 'pca_fel.npz', free_energy=fel, xedges=xe, yedges=ye)
    metrics = pd.read_csv(work / 'trajectory_metrics.csv')
    hotspots = pd.read_csv(work / 'hotspot_contacts.csv')
    summary = json.loads((work / 'md_summary.json').read_text())
    key_occ = hotspots[hotspots.resid.isin(info['key'])].groupby('resid').contact.mean()
    last20 = metrics[metrics.time_ns >= max(metrics.time_ns.max() - 20, 0)]
    adv = {'system': system, 'label': info['label'], 'sampled_frames': int(len(coords)), 'pca_stride': int(stride), 'PC1_variance_percent': float(ratio[0] * 100), 'PC2_variance_percent': float(ratio[1] * 100), 'last20_backbone_rmsd_mean_nm': float(last20.backbone_rmsd_nm.mean()), 'last20_backbone_rmsd_sd_nm': float(last20.backbone_rmsd_nm.std()), 'last20_ligand_rmsd_mean_nm': float(last20.ligand_rmsd_nm.mean()), 'last20_ligand_rmsd_sd_nm': float(last20.ligand_rmsd_nm.std()), 'last20_rg_mean_nm': float(last20.protein_rg_nm.mean()), 'last20_polar_contacts_mean': float(last20.polar_contacts.mean()), 'mean_key_hotspot_occupancy_percent': float(key_occ.mean() * 100), 'minimum_key_hotspot_occupancy_percent': float(key_occ.min() * 100)}
    sasa = parse_xvg(work / 'sasa_protein_100ns.xvg', ['time_ps', 'sasa_nm2'])
    hbond = parse_xvg(work / 'hbond_protein_ligand_100ns.xvg', ['time_ps', 'hbonds', 'pairs'])
    energy = pd.read_csv(work / 'interaction_energy.csv') if (work / 'interaction_energy.csv').exists() else None
    if energy is not None and energy.interaction.abs().max() < 1e-06:
        energy = None
    if sasa is not None:
        tail = sasa[sasa.time_ps >= max(sasa.time_ps.max() - 20000, 0)]
        adv['last20_sasa_mean_nm2'] = float(tail.sasa_nm2.mean())
        sasa.to_csv(out / 'sasa_protein_100ns.csv', index=False)
    if hbond is not None:
        tail = hbond[hbond.time_ps >= max(hbond.time_ps.max() - 20000, 0)]
        adv['last20_hbond_mean'] = float(tail.hbonds.mean())
        hbond.to_csv(out / 'hbond_protein_ligand_100ns.csv', index=False)
    if energy is not None and len(energy):
        tail = energy[energy.time_ps >= max(energy.time_ps.max() - 20000, 0)]
        adv['last20_interaction_energy_mean_kj_mol'] = float(tail.interaction.mean())
        adv['last20_interaction_energy_sd_kj_mol'] = float(tail.interaction.std())
    (out / 'advanced_summary.json').write_text(json.dumps(adv, indent=2), encoding='utf-8')
    return {'metrics': metrics, 'hotspots': hotspots, 'rmsf': pd.read_csv(work / 'protein_ca_rmsf.csv'), 'energy': energy, 'sasa': sasa, 'hbond': hbond, 'pca': pca, 'fel': (fel, xe, ye), 'dccm': dccm, 'resids': ca.resids.copy(), 'initial': initial, 'final': final_payload, 'summary': summary, 'advanced': adv}
ELEMENT_COLORS = {'C': '#F4C542', 'N': '#2D65D0', 'O': '#D94141', 'S': '#E59E24', 'P': '#8D5CA6', 'F': '#55A868', 'CL': '#55A868', 'BR': '#8B4A2D'}

def set_equal_3d(ax, xyz):
    mins, maxs = (xyz.min(axis=0), xyz.max(axis=0))
    mid = (mins + maxs) / 2
    radius = max((maxs - mins).max() / 2, 1.0)
    ax.set_xlim(mid[0] - radius, mid[0] + radius)
    ax.set_ylim(mid[1] - radius, mid[1] + radius)
    ax.set_zlim(mid[2] - radius, mid[2] + radius)

def draw_pose(ax, payload, info, title):
    ca, lig = (payload['ca'], payload['ligand'])
    ax.plot(ca[:, 0], ca[:, 1], ca[:, 2], color='#AAB4BE', lw=1.2, alpha=0.75)
    close = [r for r in payload['residues'] if r[2] <= 6.0]
    if close:
        pos = np.asarray([r[3] for r in close])
        ax.scatter(pos[:, 0], pos[:, 1], pos[:, 2], s=30, color=info['color'], alpha=0.9, depthshade=True)
    for i, j in payload['bonds']:
        ax.plot(lig[[i, j], 0], lig[[i, j], 1], lig[[i, j], 2], color='#6B5420', lw=2.2)
    for i, elem in enumerate(payload['elements']):
        ax.scatter(*lig[i], s=52, color=ELEMENT_COLORS.get(elem, '#F4C542'), edgecolor='white', linewidth=0.35, depthshade=True)
    for resid, resname, dist, pos in sorted(close, key=lambda x: x[2])[:5]:
        ax.text(*pos, f'{resname}{resid}', fontsize=6.5, color='#20262E')
    set_equal_3d(ax, np.vstack([ca, lig]))
    ax.view_init(elev=20, azim=38)
    ax.set_axis_off()
    ax.set_title(title, fontsize=10, weight='bold', pad=0)

def structure_gallery(data, which, outbase: Path, title):
    fig = plt.figure(figsize=(14, 4.6))
    for i, (system, d) in enumerate(data.items(), 1):
        ax = fig.add_subplot(1, 3, i, projection='3d')
        draw_pose(ax, d[which], SYSTEMS[system], SYSTEMS[system]['label'])
    fig.suptitle(title, fontsize=15, weight='bold')
    fig.tight_layout()
    fig.savefig(outbase.with_suffix('.png'), dpi=360, bbox_inches='tight')
    fig.savefig(outbase.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)
    for system, d in data.items():
        fig = plt.figure(figsize=(6.5, 5.5))
        ax = fig.add_subplot(111, projection='3d')
        payload = d[which]
        draw_pose(ax, payload, SYSTEMS[system], SYSTEMS[system]['label'] + ' | ' + which)
        nearby = [r[3] for r in payload['residues'] if r[2] <= 6]
        focus = np.vstack([payload['ligand'], np.asarray(nearby).reshape(-1, 3)])
        set_equal_3d(ax, focus)
        fig.tight_layout()
        fig.savefig(outbase.parent / f'{system}_{which}_pocket.png', dpi=360, bbox_inches='tight')
        fig.savefig(outbase.parent / f'{system}_{which}_pocket.pdf', bbox_inches='tight')
        plt.close(fig)

def contact_network_gallery(data, outbase: Path):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3))
    for ax, (system, d) in zip(axes, data.items()):
        info = SYSTEMS[system]
        occ = d['hotspots'].groupby('resid').contact.mean().sort_values(ascending=False)
        occ = occ[occ >= 0.05]
        n = max(len(occ), 1)
        theta = np.linspace(0, 2 * np.pi, n, endpoint=False)
        ax.scatter([0], [0], s=850, color='#F4C542', edgecolor='#5F4B16', zorder=4)
        ax.text(0, 0, 'Ligand', ha='center', va='center', fontsize=8, weight='bold')
        for angle, (resid, value) in zip(theta, occ.items()):
            x, y = (np.cos(angle), np.sin(angle))
            ax.plot([0, x], [0, y], lw=0.6 + 5 * value, color=info['color'], alpha=0.25 + 0.7 * value)
            ax.scatter([x], [y], s=90 + 170 * value, color=info['color'], edgecolor='white', zorder=3)
            ax.text(1.16 * x, 1.16 * y, f"{info['target']}:{int(resid)}\n{100 * value:.0f}%", ha='center', va='center', fontsize=7)
        ax.set(xlim=(-1.45, 1.45), ylim=(-1.45, 1.45), aspect='equal')
        ax.set_axis_off()
        ax.set_title(info['label'], fontsize=10, weight='bold')
    fig.suptitle('Dynamic interface-contact networks across 100 ns', fontsize=15, weight='bold')
    fig.tight_layout()
    fig.savefig(outbase.with_suffix('.png'), dpi=360, bbox_inches='tight')
    fig.savefig(outbase.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)

def plot_timeseries(ax, data, field, title, ylabel, rolling=5):
    for system, d in data.items():
        z = d['metrics']
        y = z[field].rolling(rolling, min_periods=1, center=True).mean()
        ax.plot(z.time_ns, y, lw=1.15, color=SYSTEMS[system]['color'], label=SYSTEMS[system]['label'])
    ax.set(xlabel='Time (ns)', ylabel=ylabel, title=title)
    ax.legend(frameon=False, fontsize=7, ncol=1)
    style_axis(ax)

def draw_panel(ax, panel, data, root, images):
    if panel == 'A':
        ax.imshow(plt.imread(images['initial']))
        ax.set_axis_off()
        ax.set_title('A  Docking poses at MD initiation', loc='left', weight='bold')
    elif panel == 'B':
        ax.imshow(plt.imread(images['final']))
        ax.set_axis_off()
        ax.set_title('B  Binding poses after 100 ns', loc='left', weight='bold')
    elif panel == 'C':
        plot_timeseries(ax, data, 'backbone_rmsd_nm', 'C  Protein backbone stability', 'RMSD (nm)')
    elif panel == 'D':
        plot_timeseries(ax, data, 'ligand_rmsd_nm', 'D  Ligand pose stability', 'RMSD (nm)')
    elif panel == 'E':
        for system, d in data.items():
            z = d['rmsf']
            ax.plot(z.resid, z.rmsf_nm, lw=1.15, color=SYSTEMS[system]['color'], label=SYSTEMS[system]['label'])
        ax.set(xlabel='Residue', ylabel='Cα RMSF (nm)', title='E  Residue-level flexibility')
        ax.legend(frameon=False, fontsize=7)
        style_axis(ax)
    elif panel == 'F':
        rows = []
        for system, d in data.items():
            z = d['metrics']
            z = z[z.time_ns >= z.time_ns.max() - 20]
            for field, label in [('backbone_rmsd_nm', 'Protein'), ('ligand_rmsd_nm', 'Ligand')]:
                rows.append(pd.DataFrame({'value': z[field], 'component': label, 'system': SYSTEMS[system]['label']}))
        tab = pd.concat(rows, ignore_index=True)
        sns.violinplot(data=tab, x='system', y='value', hue='component', split=True, inner='quart', cut=0, palette=['#8E9AA6', '#F4C542'], ax=ax)
        ax.set(xlabel='', ylabel='Last-20-ns RMSD (nm)', title='F  Late-stage RMSD distributions')
        ax.tick_params(axis='x', rotation=12)
        ax.legend(frameon=False, fontsize=7)
        style_axis(ax)
    elif panel == 'G':
        plot_timeseries(ax, data, 'protein_rg_nm', 'G  Protein compactness', 'Radius of gyration (nm)')
    elif panel == 'H':
        any_sasa = any((d['sasa'] is not None for d in data.values()))
        if any_sasa:
            for system, d in data.items():
                z = d['sasa']
                if z is not None:
                    ax.plot(z.time_ps / 1000, z.sasa_nm2, lw=1, color=SYSTEMS[system]['color'], label=SYSTEMS[system]['label'])
            ax.set(xlabel='Time (ns)', ylabel='Protein SASA (nm²)', title='H  Solvent-accessible surface area')
            ax.legend(frameon=False, fontsize=7)
            style_axis(ax)
        else:
            plot_timeseries(ax, data, 'polar_contacts', 'H  Protein–ligand polar contacts', 'Contact count')
    elif panel == 'I':
        used_hbond = any((d['hbond'] is not None for d in data.values()))
        if used_hbond:
            for system, d in data.items():
                z = d['hbond']
                if z is not None:
                    ax.plot(z.time_ps / 1000, z.hbonds, lw=1, color=SYSTEMS[system]['color'], label=SYSTEMS[system]['label'])
            ax.set(xlabel='Time (ns)', ylabel='H-bond count', title='I  Protein–ligand hydrogen bonds')
            ax.legend(frameon=False, fontsize=7)
            style_axis(ax)
        else:
            plot_timeseries(ax, data, 'ligand_heavy_atoms_in_contact', 'I  Interface contact dynamics', 'Ligand atoms in contact')
    elif panel == 'J':
        labels = []
        for system, info in SYSTEMS.items():
            labels += [f"{info['target']}:{r}" for r in info['key'] if f"{info['target']}:{r}" not in labels]
        mat = np.full((len(data), len(labels)), np.nan)
        for i, (system, d) in enumerate(data.items()):
            occ = d['hotspots'].groupby('resid').contact.mean() * 100
            for r in SYSTEMS[system]['key']:
                lab = f"{SYSTEMS[system]['target']}:{r}"
                if r in occ.index:
                    mat[i, labels.index(lab)] = occ.loc[r]
        sns.heatmap(mat, mask=np.isnan(mat), cmap='mako', vmin=0, vmax=100, annot=True, fmt='.0f', linewidths=0.5, xticklabels=labels, yticklabels=[SYSTEMS[x]['label'] for x in data], cbar_kws={'label': 'Occupancy (%)', 'shrink': 0.75}, ax=ax)
        ax.tick_params(axis='x', rotation=45, labelsize=7)
        ax.tick_params(axis='y', rotation=0, labelsize=7)
        ax.set_title('J  Functional hotspot retention', loc='left', weight='bold')
    elif panel == 'K':
        any_energy = False
        for system, d in data.items():
            z = d['energy']
            if z is not None and len(z) and (z.interaction.abs().max() > 1e-06):
                any_energy = True
                ax.plot(z.time_ps / 1000, z.interaction.rolling(10, min_periods=1, center=True).mean(), lw=0.9, color=SYSTEMS[system]['color'], label=SYSTEMS[system]['label'])
        if any_energy:
            ax.set(xlabel='Time (ns)', ylabel='Coul-SR + LJ-SR (kJ/mol)', title='K  Interaction-energy proxy')
            ax.legend(frameon=False, fontsize=7)
            style_axis(ax)
        else:
            plot_timeseries(ax, data, 'key_hotspots_retained', 'K  Retained interface hotspots', 'Residue count')
    elif panel == 'L':
        ax.imshow(plt.imread(images['pca']))
        ax.set_axis_off()
        ax.set_title('L  PCA within each independent system', loc='left', weight='bold')
    elif panel == 'M':
        ax.imshow(plt.imread(images['fel']))
        ax.set_axis_off()
        ax.set_title('M  Sampled relative free-energy landscapes', loc='left', weight='bold')
    elif panel == 'N':
        ax.imshow(plt.imread(images['dccm']))
        ax.set_axis_off()
        ax.set_title('N  Cα dynamic cross-correlation maps', loc='left', weight='bold')

def save_panel(out: Path, panel: str, data, root, images):
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    draw_panel(ax, panel, data, root, images)
    fig.tight_layout()
    fig.savefig(out / f'Panel_{panel}.png', dpi=360, bbox_inches='tight')
    fig.savefig(out / f'Panel_{panel}.pdf', bbox_inches='tight')
    plt.close(fig)

def dccm_gallery(data, outbase: Path):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    for ax, (system, d) in zip(axes, data.items()):
        sns.heatmap(d['dccm'], cmap='vlag', vmin=-1, vmax=1, center=0, square=True, xticklabels=False, yticklabels=False, cbar=system == 'FTH1_3HAA', cbar_kws={'label': 'Correlation'}, ax=ax)
        ax.set_title(SYSTEMS[system]['label'], fontsize=10, weight='bold')
        ax.set(xlabel='Residue', ylabel='Residue')
    fig.suptitle('Cα dynamic cross-correlation maps', fontsize=15, weight='bold')
    fig.tight_layout()
    fig.savefig(outbase.with_suffix('.png'), dpi=360, bbox_inches='tight')
    fig.savefig(outbase.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)

def write_reports(root: Path, out: Path, data):
    rows = [d['advanced'] for d in data.values()]
    table = pd.DataFrame(rows)
    table.to_csv(out / 'source_data' / 'advanced_100ns_summary.csv', index=False)
    cn = ['# 100 ns分子动力学与对接构象结果解释', '', '## 分体系结论', '']
    en = ['# Interpretation of docking poses and 100-ns molecular dynamics', '']
    for system, d in data.items():
        a = d['advanced']
        lig = a['last20_ligand_rmsd_mean_nm']
        bb = a['last20_backbone_rmsd_mean_nm']
        occ = a['mean_key_hotspot_occupancy_percent']
        if lig < 0.5 and occ >= 50:
            pose_cn, pose_en = ('配体位移与关键接触共同支持初始口袋内的构象持续性', 'ligand displacement and key contacts jointly support persistence in the initial pocket')
        else:
            pose_cn, pose_en = ('当前数据未充分支持初始对接姿势的持续保持，需结合接触时间图判断重排或离位', 'the initial docking pose is not sufficiently retained; contact timelines are needed to distinguish rearrangement from displacement')
        cn.append(f"- **{SYSTEMS[system]['label']}**：骨架RMSD为{bb:.3f} nm，配体RMSD为{lig:.3f} nm，关键位点平均占有率为{occ:.1f}%；{pose_cn}。PC1/PC2解释{a['PC1_variance_percent']:.1f}%/{a['PC2_variance_percent']:.1f}%的构象变异。")
        en.append(f"- **{SYSTEMS[system]['label']}**: final-20-ns backbone RMSD {bb:.3f} nm, ligand RMSD {lig:.3f} nm, and mean key-hotspot occupancy {occ:.1f}%; {pose_en}. PC1/PC2 explained {a['PC1_variance_percent']:.1f}%/{a['PC2_variance_percent']:.1f}% of conformational variance.")
    cn += ['', '## 论文中可使用的总体解释', '', '100 ns模拟用于检验候选复合体在显式溶剂环境中的构象持续性。蛋白骨架RMSD与RMSF反映整体稳定性和局部柔性；配体RMSD、氢键/极性接触及关键残基占有率共同反映对接姿势是否能够维持；Rg和SASA评估蛋白紧致度与溶剂暴露；PCA、自由能景观和DCCM用于判断复合体是否集中于有限构象盆地以及远程协同运动是否发生改变。多个指标方向一致时，可支持候选物形成持续的界面结合模式。', '', '这些结果不能单独证明抑制活性或真实结合自由能。对接评分和Coul-SR+LJ-SR仅用于候选优先级排序；后续仍需独立重复模拟、MM/PBSA或FEP，以及SPR、MST、酶学或细胞实验验证。']
    en += ['', 'The simulations test conformational persistence in explicit solvent. Concordance among backbone/ligand RMSD, RMSF, compactness, solvent exposure, polar contacts, hotspot occupancy, PCA/free-energy basins and DCCM supports a persistent interface-binding mode. Docking scores and short-range Coulomb-plus-Lennard-Jones energies are prioritisation metrics rather than binding free energies; replicate simulations and experimental validation remain necessary.']
    (out / 'MD_100ns_conclusions_CN.md').write_text('\n'.join(cn), encoding='utf-8')
    (out / 'MD_100ns_conclusions_EN.md').write_text('\n'.join(en), encoding='utf-8')
    caption = '# Figure legend\n\nPanels A–B compare the docked starting poses with final 100-ns conformations. Panels C–K quantify global stability, ligand-pose persistence, local flexibility, compactness, solvent exposure, protein–ligand contacts, hotspot occupancy and short-range interaction energy. Panels L–N show conformational sampling, PCA-derived free-energy contours and Cα dynamic cross-correlations. Trajectories were analysed after backbone alignment; advanced analyses sampled at most 800 evenly spaced frames per system.\n'
    (out / 'Figure_MD100ns_caption_EN.md').write_text(caption, encoding='utf-8')
    blocks = []
    for system, d in data.items():
        z = d['metrics'].copy()
        z['block_start_ns'] = np.minimum(z.time_ns // 20 * 20, 80)
        numeric = z.select_dtypes(include='number').columns.difference(['time_ns', 'block_start_ns'])
        tab = z.groupby('block_start_ns')[numeric].mean().reset_index()
        tab.insert(0, 'system', system)
        blocks.append(tab)
    pd.concat(blocks).to_csv(out / 'source_data' / 'twenty_ns_block_means.csv', index=False)
    notes = '# Analysis corrections and limits\n\nThe original index used an empty LIG group despite ligand atoms being present\nin the production topology (49, 57 and 17 total atoms, respectively). The index\nwas rebuilt using actual UNL/LIG topology selections. Hydrogen bonds were\nrecomputed with non-empty groups; original zero traces are superseded.\n\nProtein and ligand molecules were reconstructed using topology bonds and the\ntriclinic cell. The nearest ligand periodic image was selected relative to the\nprotein before backbone alignment. Minimum distances and centroid displacement\nare supplied to assess ligand movement alongside RMSD. Real diffusion remains\nvisible; high RMSD alone does not establish dissociation.\n\nRecorded protein-ligand interaction-energy series were identically zero and are\nexcluded as invalid group outputs. No binding free energy is claimed. A corrected\nenergy rerun would be required for energetic analysis.\n\nPCA and relative occupancy-based free-energy landscapes use separate bases for\neach system; axes cannot be compared across proteins. These exploratory surfaces\ndo not establish thermodynamic convergence or binding affinity. Only one 100-ns\ntrajectory per complex was run; frames are correlated and are not replicates.\n\nFTH1 residue numbering is sequential simulation numbering; 3-HAA residues 27/55\nmap to author S31/S59. Initial structures are MD-initialised docked poses after\npreparation/equilibration, not raw unmodified docking files.\n'
    (out / 'ANALYSIS_QC_AND_LIMITS_EN.md').write_text(notes, encoding='utf-8')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    args = ap.parse_args()
    root = Path(args.root)
    out = root / 'figures' / 'Figure_VS_MD100ns_rich'
    panels, structures, source = (out / 'panels', out / 'structures', out / 'source_data')
    for p in (out, panels, structures, source):
        p.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style='whitegrid', font_scale=0.92)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.facecolor': 'white'})
    data = {system: analyse_advanced(root, system, info) for system, info in SYSTEMS.items()}
    fig, axes = plt.subplots(3, 3, figsize=(17, 12), constrained_layout=True)
    for row, (system, d) in enumerate(data.items()):
        info = SYSTEMS[system]
        z = d['metrics']
        ax = axes[row, 0]
        if 'minimum_protein_ligand_distance_nm' in z:
            ax.plot(z.time_ns, z.minimum_protein_ligand_distance_nm, color=info['color'], lw=1)
            ax.axhline(0.45, color='gray', ls='--', lw=0.8, label='0.45-nm contact cutoff')
            ax.legend(frameon=False, fontsize=7)
        ax.set(title=info['label'], xlabel='Time (ns)', ylabel='Minimum heavy-atom distance (nm)')
        h = d['hotspots'].copy()
        h['bin_ns'] = (h.time_ns // 1).clip(upper=99)
        mat = h.pivot_table(index='resid', columns='bin_ns', values='contact', aggfunc='mean')
        sns.heatmap(mat, ax=axes[row, 1], cmap='mako', vmin=0, vmax=1, xticklabels=20, yticklabels=True, cbar_kws={'label': 'Contact fraction'})
        axes[row, 1].set(title='Interface contact timeline', xlabel='Time bin (ns)', ylabel='Residue')
        ax = axes[row, 2]
        if 'ligand_centroid_displacement_nm' in z:
            ax.plot(z.time_ns, z.ligand_centroid_displacement_nm, color=info['color'], lw=1)
        ax.set(title='Displacement from initial pose', xlabel='Time (ns)', ylabel='Ligand-centroid displacement (nm)')
    fig.savefig(out / 'Figure_InterfaceResidence_Diagnostics.png', dpi=320)
    fig.savefig(out / 'Figure_InterfaceResidence_Diagnostics.pdf')
    plt.close(fig)
    initial_base = structures / 'Docking_pose_initial'
    final_base = structures / 'MD_pose_100ns_final'
    contact_base = structures / 'Dynamic_contact_networks'
    dccm_base = source / 'DCCM_gallery'
    structure_gallery(data, 'initial', initial_base, 'Docking poses at molecular-dynamics initiation')
    structure_gallery(data, 'final', final_base, 'Final binding poses after 100-ns molecular dynamics')
    contact_network_gallery(data, contact_base)
    dccm_gallery(data, dccm_base)
    for mode in ('pca', 'fel'):
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
        for ax, (system, d) in zip(axes, data.items()):
            if mode == 'pca':
                z = d['pca']
                art = ax.scatter(z.PC1_nm, z.PC2_nm, c=z.time_ns, vmin=0, vmax=100, cmap='viridis', s=10)
                fig.colorbar(art, ax=ax, label='Time (ns)', shrink=0.7)
            else:
                f, xe, ye = d['fel']
                masked = np.ma.masked_where(f >= f.max() - 0.01, f)
                art = ax.pcolormesh(xe, ye, masked.T, cmap='magma_r', vmin=0, vmax=8, shading='auto')
                fig.colorbar(art, ax=ax, label='Relative F (kJ/mol)', shrink=0.7)
            a = d['advanced']
            ax.set(title=SYSTEMS[system]['label'], xlabel=f"PC1 ({a['PC1_variance_percent']:.1f}%)", ylabel=f"PC2 ({a['PC2_variance_percent']:.1f}%)")
        fig.savefig(source / f'{mode}_separate.png', dpi=320)
        fig.savefig(source / f'{mode}_separate.pdf')
        plt.close(fig)
    images = {'initial': initial_base.with_suffix('.png'), 'final': final_base.with_suffix('.png'), 'dccm': dccm_base.with_suffix('.png'), 'pca': source / 'pca_separate.png', 'fel': source / 'fel_separate.png'}
    panel_ids = list('ABCDEFGHIJKLMN')
    for panel in panel_ids:
        save_panel(panels, panel, data, root, images)
    fig, axes = plt.subplots(7, 2, figsize=(20, 30), constrained_layout=True)
    for ax, panel in zip(axes.ravel(), panel_ids):
        draw_panel(ax, panel, data, root, images)
    fig.suptitle('Structure-guided prioritisation of ICAM1 and FTH1 ligands: docking poses and 100-ns molecular dynamics', fontsize=19, weight='bold')
    fig.savefig(out / 'Figure_VirtualScreening_MD100ns_Rich.png', dpi=360, bbox_inches='tight')
    fig.savefig(out / 'Figure_VirtualScreening_MD100ns_Rich.pdf', bbox_inches='tight')
    plt.close(fig)
    write_reports(root, out, data)
    print(out)
if __name__ == '__main__':
    main()
