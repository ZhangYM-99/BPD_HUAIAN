# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Deterministic, scaffold-diverse prefilter of the local 1.65 M compound library."""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import heapq
import json
import multiprocessing as mp
import os
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.*')
FIELDS = ['target', 'compound_id', 'smiles', 'inchikey', 'scaffold', 'mw', 'clogp', 'tpsa', 'hbd', 'hba', 'rotb', 'aromatic_rings', 'qed', 'iupac', 'mfcd', 'hit_id', 'supplier_id', 'priority', 'alert']

def prop(mol, name, default=''):
    return mol.GetProp(name).strip() if mol.HasProp(name) else default

def number(mol, names, fallback):
    for name in names:
        value = prop(mol, name)
        if value:
            try:
                return float(value)
            except ValueError:
                pass
    return float(fallback())

def stable_priority(target: str, key: str) -> int:
    return int.from_bytes(hashlib.blake2b(f'{target}|{key}'.encode(), digest_size=8).digest(), 'big')

def target_pass(target, mw, clogp, tpsa, hbd, hba, rotb, aromatic_rings):
    common = 160 <= mw <= 520 and -1.5 <= clogp <= 5.2 and (20 <= tpsa <= 140)
    common = common and hbd <= 5 and (hba <= 11) and (rotb <= 10) and (1 <= aromatic_rings <= 5)
    if not common:
        return False
    if target == 'ICAM1':
        return 230 <= mw <= 500 and -0.2 <= clogp <= 4.8 and (35 <= tpsa <= 120) and (hba >= 2)
    return 170 <= mw <= 460 and -0.8 <= clogp <= 4.5 and (30 <= tpsa <= 125) and (hbd >= 1) and (hba >= 2)

def process_one(args):
    sdf_path, out_dir, per_chunk = args
    out_dir = Path(out_dir)
    stem = Path(sdf_path).stem
    best = {'ICAM1': {}, 'FTH1': {}}
    seen = invalid = 0
    with open(sdf_path, 'rb') as handle:
        supplier = Chem.ForwardSDMolSupplier(handle, sanitize=True, removeHs=True, strictParsing=False)
        for mol in supplier:
            seen += 1
            if mol is None:
                invalid += 1
                continue
            if prop(mol, 'in_stock', 'true').lower() not in {'true', '1', 'yes'}:
                continue
            smiles = prop(mol, 'smile') or Chem.MolToSmiles(mol, isomericSmiles=True)
            if not smiles or '.' in smiles:
                continue
            if any((a.GetAtomicNum() not in {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53} for a in mol.GetAtoms())):
                continue
            formal_charge = sum((a.GetFormalCharge() for a in mol.GetAtoms()))
            if abs(formal_charge) > 1:
                continue
            mw = number(mol, ['Mol Weight', 'MW'], lambda: Descriptors.MolWt(mol))
            clogp = number(mol, ['clogp', 'logp'], lambda: Crippen.MolLogP(mol))
            tpsa = number(mol, ['psa', 'tpsa'], lambda: rdMolDescriptors.CalcTPSA(mol))
            hbd = int(round(number(mol, ['hbd'], lambda: Lipinski.NumHDonors(mol))))
            hba = int(round(number(mol, ['hba'], lambda: Lipinski.NumHAcceptors(mol))))
            rotb = int(round(number(mol, ['rotb'], lambda: Lipinski.NumRotatableBonds(mol))))
            aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            scaffold = scaffold or Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            compound_id = prop(mol, 'CdId') or prop(mol, 'hit_id') or f'{stem}_{seen}'
            inchikey = prop(mol, 'inchikey').replace('InChIKey=', '')
            key = inchikey or Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            for target in ('ICAM1', 'FTH1'):
                if not target_pass(target, mw, clogp, tpsa, hbd, hba, rotb, aromatic_rings):
                    continue
                priority = stable_priority(target, key)
                old = best[target].get(scaffold)
                if old is None or priority < old[0]:
                    best[target][scaffold] = (priority, {'target': target, 'compound_id': compound_id, 'smiles': smiles, 'inchikey': inchikey, 'scaffold': scaffold, 'mw': round(mw, 4), 'clogp': round(clogp, 4), 'tpsa': round(tpsa, 4), 'hbd': hbd, 'hba': hba, 'rotb': rotb, 'aromatic_rings': aromatic_rings, 'qed': '', 'iupac': prop(mol, 'iupac'), 'mfcd': prop(mol, 'mfcdnumber'), 'hit_id': prop(mol, 'hit_id'), 'supplier_id': prop(mol, 'supplier_id'), 'priority': priority, 'alert': ''})
            if seen % 100000 == 0:
                print(json.dumps({'file': stem, 'seen': seen, 'invalid': invalid, 'ICAM1_scaffolds': len(best['ICAM1']), 'FTH1_scaffolds': len(best['FTH1'])}), flush=True)
    outputs = []
    for target in ('ICAM1', 'FTH1'):
        rows = [item[1] for item in heapq.nsmallest(per_chunk, best[target].values(), key=lambda x: x[0])]
        path = out_dir / f'{stem}.{target}.candidates.tsv.gz'
        with gzip.open(path, 'wt', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        outputs.append((target, str(path), seen, invalid, len(best[target]), len(rows)))
    return outputs

def build_alert_catalog():
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog(params)

def merge_target(target, paths, out_path, n_final):
    pool = []
    for path in paths:
        with gzip.open(path, 'rt') as handle:
            pool.extend(csv.DictReader(handle, delimiter='\t'))
    pool.sort(key=lambda x: int(x['priority']))
    catalog = build_alert_catalog()
    selected, used_scaffolds, used_keys = ([], set(), set())
    for row in pool:
        if row['scaffold'] in used_scaffolds or row['inchikey'] in used_keys:
            continue
        mol = Chem.MolFromSmiles(row['smiles'])
        if mol is None:
            continue
        match = catalog.GetFirstMatch(mol)
        if match is not None:
            continue
        row['qed'] = round(float(QED.qed(mol)), 5)
        row['alert'] = 'none'
        selected.append(row)
        used_scaffolds.add(row['scaffold'])
        used_keys.add(row['inchikey'])
        if len(selected) >= n_final:
            break
    if target == 'FTH1':
        control_smiles = 'C1=CC(=C(C(=C1)O)N)C(=O)O'
        control = Chem.MolFromSmiles(control_smiles)
        selected.append({'target': 'FTH1', 'compound_id': 'CONTROL_3HAA', 'smiles': control_smiles, 'inchikey': 'WJXSWCUQABXPFS-UHFFFAOYSA-N', 'scaffold': 'c1ccccc1', 'mw': round(Descriptors.MolWt(control), 4), 'clogp': round(Crippen.MolLogP(control), 4), 'tpsa': round(rdMolDescriptors.CalcTPSA(control), 4), 'hbd': Lipinski.NumHDonors(control), 'hba': Lipinski.NumHAcceptors(control), 'rotb': Lipinski.NumRotatableBonds(control), 'aromatic_rings': rdMolDescriptors.CalcNumAromaticRings(control), 'qed': round(float(QED.qed(control)), 5), 'iupac': '2-amino-3-hydroxybenzoic acid', 'mfcd': '', 'hit_id': 'PubChem CID 86', 'supplier_id': 'positive control', 'priority': -1, 'alert': 'experimental FTH1 binder'})
    with gzip.open(out_path, 'wt', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(selected)
    return (len(pool), len(selected))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sdf-dir', required=True)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--n-final', type=int, default=12000)
    ap.add_argument('--per-chunk', type=int, default=40000)
    ap.add_argument('--workers', type=int, default=4)
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    files = sorted((str(p) for p in Path(args.sdf_dir).glob('*.sdf')))
    if not files:
        raise SystemExit('No SDF files found')
    with mp.Pool(min(args.workers, len(files))) as pool:
        results = pool.map(process_one, [(p, str(out_dir), args.per_chunk) for p in files])
    manifest = [x for group in results for x in group]
    summary = {'chunks': manifest, 'targets': {}}
    for target in ('ICAM1', 'FTH1'):
        paths = [x[1] for x in manifest if x[0] == target]
        merged = out_dir / f'{target}.screening_set.tsv.gz'
        n_pool, n_selected = merge_target(target, paths, merged, args.n_final)
        summary['targets'][target] = {'candidate_pool': n_pool, 'selected': n_selected, 'file': str(merged)}
    with open(out_dir / 'prefilter_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
if __name__ == '__main__':
    main()
