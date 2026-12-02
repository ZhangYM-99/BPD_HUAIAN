# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Extract target chains, define evidence-based boxes, and prepare Vina receptors."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from openbabel import openbabel as ob
TARGETS = {'ICAM1_LFA1': {'pdb': '1MQ8.pdb', 'chain': 'A', 'residues': [29, 30, 34, 38, 39, 41, 64, 66, 68, 73, 75], 'padding': 4.5, 'min_size': [24.0, 28.0, 20.0], 'evidence': 'ICAM1 D1 residues at the LFA-1 interface; E34 is the metal-coordinating hotspot'}, 'FTH1_NCOA4': {'pdb': '8QU9.pdb', 'chain': 'A', 'residues': [22, 23, 27, 30, 82, 87, 90, 111], 'padding': 4.5, 'min_size': [22.0, 26.0, 24.0], 'evidence': '2024 cryo-EM NCOA4-binding cleft centered on FTH1 R23'}, 'FTH1_3HAA': {'pdb': '1FHA.pdb', 'chain': 'A', 'residues': [31, 59], 'padding': 7.0, 'min_size': [18.0, 18.0, 18.0], 'evidence': 'experimentally reported 3-HAA docking region around FTH1 S31/S59'}}

def extract_chain(source: Path, dest: Path, chain: str):
    keep = []
    with source.open() as handle:
        for line in handle:
            if line.startswith('ATOM  ') and line[21] == chain:
                keep.append(line)
    if not keep:
        raise RuntimeError(f'No ATOM records for chain {chain} in {source}')
    with dest.open('w') as handle:
        handle.write(f'REMARK extracted chain {chain} from {source.name}\n')
        handle.writelines(keep)
        handle.write('TER\nEND\n')

def residue_box(pdb_file: Path, chain: str, residues, padding, min_size):
    structure = PDBParser(QUIET=True).get_structure('target', str(pdb_file))
    chain_obj = structure[0][chain]
    points, found = ([], [])
    for residue in chain_obj:
        if residue.id[1] in residues:
            found.append({'number': residue.id[1], 'name': residue.resname})
            points.extend((atom.coord for atom in residue if atom.element != 'H'))
    missing = sorted(set(residues) - {x['number'] for x in found})
    if missing:
        raise RuntimeError(f'Missing residues {missing} in {pdb_file}:{chain}')
    xyz = np.asarray(points, dtype=float)
    center = (xyz.min(axis=0) + xyz.max(axis=0)) / 2
    size = np.maximum(xyz.max(axis=0) - xyz.min(axis=0) + 2 * padding, np.asarray(min_size))
    return (center.round(3).tolist(), size.round(3).tolist(), found)

def prepare_openbabel(source: Path, dest: Path):
    """Add polar hydrogens/Gasteiger charges and write a rigid PDBQT receptor."""
    conv = ob.OBConversion()
    if not conv.SetInAndOutFormats('pdb', 'pdbqt'):
        raise RuntimeError('OpenBabel PDB/PDBQT formats unavailable')
    conv.AddOption('r', ob.OBConversion.OUTOPTIONS)
    mol = ob.OBMol()
    if not conv.ReadFile(mol, str(source)):
        raise RuntimeError(f'OpenBabel failed to read {source}')
    mol.ConnectTheDots()
    mol.PerceiveBondOrders()
    mol.AddHydrogens(False, True, 7.4)
    model = ob.OBChargeModel.FindType('gasteiger')
    if model is None or not model.ComputeCharges(mol):
        raise RuntimeError('Gasteiger charge assignment failed')
    if not conv.WriteFile(mol, str(dest)):
        raise RuntimeError(f'OpenBabel failed to write {dest}')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--structure-dir', required=True)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--pythonpath', default='')
    args = ap.parse_args()
    structure_dir = Path(args.structure_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if args.pythonpath:
        env['PYTHONPATH'] = args.pythonpath + os.pathsep + env.get('PYTHONPATH', '')
        env['PATH'] = str(Path(args.pythonpath) / 'bin') + os.pathsep + env.get('PATH', '')
    manifest = {}
    for name, spec in TARGETS.items():
        source = structure_dir / spec['pdb']
        receptor_pdb = out_dir / f'{name}.pdb'
        extract_chain(source, receptor_pdb, spec['chain'])
        center, size, residues = residue_box(source, spec['chain'], spec['residues'], spec['padding'], spec['min_size'])
        pdbqt = out_dir / f'{name}.pdbqt'
        prepare_openbabel(receptor_pdb, pdbqt)
        method = 'OpenBabel 3.1.1/Gasteiger, rigid receptor, pH 7.4'
        manifest[name] = {**spec, 'source': str(source), 'receptor_pdb': str(receptor_pdb), 'receptor_pdbqt': str(pdbqt), 'center': center, 'size': size, 'resolved_residues': residues, 'preparation': method}
    with (out_dir / 'receptor_manifest.json').open('w') as handle:
        json.dump(manifest, handle, indent=2)
    print(json.dumps(manifest, indent=2))
if __name__ == '__main__':
    main()
