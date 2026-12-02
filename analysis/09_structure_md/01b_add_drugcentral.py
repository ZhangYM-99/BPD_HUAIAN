# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Append named DrugCentral compounds to both target screening sets for repurposing."""
from __future__ import annotations
import argparse
import csv
import gzip
import json
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.*')
FIELDS = ['target', 'compound_id', 'smiles', 'inchikey', 'scaffold', 'mw', 'clogp', 'tpsa', 'hbd', 'hba', 'rotb', 'aromatic_rings', 'qed', 'iupac', 'mfcd', 'hit_id', 'supplier_id', 'priority', 'alert']

def standardize(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
    try:
        mol = rdMolStandardize.Uncharger().uncharge(mol)
    except Exception:
        pass
    Chem.SanitizeMol(mol)
    return mol

def row_from_mol(mol, dcid, name, target):
    if any((a.GetAtomicNum() not in {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53} for a in mol.GetAtoms())):
        return None
    mw = Descriptors.MolWt(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    hba = Lipinski.NumHAcceptors(mol)
    hbd = Lipinski.NumHDonors(mol)
    if not (120 <= mw <= 750 and tpsa <= 210 and (rotb <= 18) and (hba <= 18) and (hbd <= 8)):
        return None
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or Chem.MolToSmiles(mol, isomericSmiles=False)
    return {'target': target, 'compound_id': f'DRUGCENTRAL_{dcid}', 'smiles': smiles, 'inchikey': Chem.MolToInchiKey(mol), 'scaffold': scaffold, 'mw': round(mw, 4), 'clogp': round(Crippen.MolLogP(mol), 4), 'tpsa': round(tpsa, 4), 'hbd': hbd, 'hba': hba, 'rotb': rotb, 'aromatic_rings': rdMolDescriptors.CalcNumAromaticRings(mol), 'qed': round(float(QED.qed(mol)), 5), 'iupac': name, 'mfcd': '', 'hit_id': str(dcid), 'supplier_id': 'DrugCentral', 'priority': 0, 'alert': 'approved/marketed drug repurposing set'}

def load_drugs(smiles_tsv, latest_sdf_gz):
    drugs = {}
    with open(smiles_tsv, newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            mol = standardize(row['SMILES'])
            if mol is not None:
                drugs[Chem.MolToInchiKey(mol)] = (mol, row['ID'], row['INN'])
    if latest_sdf_gz and Path(latest_sdf_gz).exists():
        with gzip.open(latest_sdf_gz, 'rb') as handle:
            for mol in Chem.ForwardSDMolSupplier(handle, sanitize=True, removeHs=True, strictParsing=False):
                if mol is None:
                    continue
                dcid = mol.GetProp('ID') if mol.HasProp('ID') else 'latest'
                name = mol.GetProp('PREFERRED_NAME') if mol.HasProp('PREFERRED_NAME') else mol.GetProp('_Name') if mol.HasProp('_Name') else ''
                mol = standardize(Chem.MolToSmiles(mol, isomericSmiles=True))
                if mol is None:
                    continue
                drugs[Chem.MolToInchiKey(mol)] = (mol, dcid, name)
    return drugs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--prefilter-dir', required=True)
    ap.add_argument('--drugcentral-tsv', required=True)
    ap.add_argument('--latest-sdf-gz', default='')
    args = ap.parse_args()
    directory = Path(args.prefilter_dir)
    drugs = load_drugs(args.drugcentral_tsv, args.latest_sdf_gz)
    added = {}
    for target in ('ICAM1', 'FTH1'):
        path = directory / f'{target}.screening_set.tsv.gz'
        with gzip.open(path, 'rt') as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        used = {x['inchikey'] for x in rows}
        new_rows = []
        for key, (mol, dcid, name) in drugs.items():
            if key in used:
                continue
            row = row_from_mol(mol, dcid, name, target)
            if row:
                new_rows.append(row)
                used.add(key)
        rows.extend(new_rows)
        with gzip.open(path, 'wt', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        added[target] = {'drugcentral_added': len(new_rows), 'total_screening_set': len(rows)}
    summary_path = directory / 'prefilter_summary.json'
    summary = json.load(open(summary_path))
    summary['drugcentral'] = added
    with open(summary_path, 'w') as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps({'unique_drugs': len(drugs), **added}, indent=2))
if __name__ == '__main__':
    main()
