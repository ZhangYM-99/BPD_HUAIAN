# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Generate reproducible 3D conformers and Meeko PDBQT strings for selected ligands."""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
RDLogger.DisableLog('rdApp.*')

def prepare(row):
    try:
        mol = Chem.MolFromSmiles(row['smiles'])
        if mol is None:
            raise ValueError('SMILES parsing failed')
        mol = Chem.AddHs(mol)
        seed = int.from_bytes(hashlib.blake2b(row['compound_id'].encode(), digest_size=4).digest(), 'big') & 2147483647
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            if AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True) != 0:
                raise ValueError('3D embedding failed')
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=300)
        setups = MoleculePreparation().prepare(mol)
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            raise ValueError(err)
        return {'compound_id': row['compound_id'], 'target': row['target'], 'smiles': row['smiles'], 'inchikey': row.get('inchikey', ''), 'scaffold': row.get('scaffold', ''), 'mw': float(row['mw']), 'clogp': float(row['clogp']), 'tpsa': float(row['tpsa']), 'qed': float(row['qed']), 'hbd': int(row['hbd']), 'hba': int(row['hba']), 'rotb': int(row['rotb']), 'heavy_atoms': int(Descriptors.HeavyAtomCount(mol)), 'iupac': row.get('iupac', ''), 'mfcd': row.get('mfcd', ''), 'hit_id': row.get('hit_id', ''), 'supplier_id': row.get('supplier_id', ''), 'alert': row.get('alert', ''), 'pdbqt': pdbqt, 'error': ''}
    except Exception as exc:
        return {'compound_id': row.get('compound_id', 'unknown'), 'error': repr(exc)}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--errors', required=True)
    ap.add_argument('--workers', type=int, default=24)
    args = ap.parse_args()
    with gzip.open(args.input, 'rt') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    ok_count = error_count = 0
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, 'wt') as out, open(args.errors, 'w') as errors, mp.Pool(args.workers) as pool:
        for i, result in enumerate(pool.imap_unordered(prepare, rows, chunksize=20), start=1):
            if result.get('error'):
                errors.write(json.dumps(result) + '\n')
                error_count += 1
            else:
                out.write(json.dumps(result, separators=(',', ':')) + '\n')
                ok_count += 1
            if i % 1000 == 0:
                print(json.dumps({'processed': i, 'ok': ok_count, 'errors': error_count}), flush=True)
    print(json.dumps({'input': len(rows), 'ok': ok_count, 'errors': error_count, 'output': args.output}, indent=2))
if __name__ == '__main__':
    main()
