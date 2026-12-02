# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Two-stage parallel AutoDock Vina screening with high-exhaustiveness redocking."""
from __future__ import annotations
import argparse
import csv
import gzip
import json
import math
import multiprocessing as mp
import time
from pathlib import Path
from vina import Vina
V = None

def init_worker(receptor, center, size, seed):
    global V
    V = Vina(sf_name='vina', cpu=1, seed=seed, verbosity=0)
    V.set_receptor(receptor)
    V.compute_vina_maps(center=center, box_size=size)

def dock_one(task):
    row, exhaustiveness, n_poses, keep_pose = task
    try:
        V.set_ligand_from_string(row['pdbqt'])
        V.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
        energies = V.energies(n_poses=n_poses)
        score = float(energies[0][0])
        result = {k: v for k, v in row.items() if k != 'pdbqt'}
        result.update({'score': score, 'ligand_efficiency': -score / max(int(row['heavy_atoms']), 1), 'error': ''})
        if keep_pose:
            result['pose_pdbqt'] = V.poses(n_poses=1, energy_range=10.0)
        return result
    except Exception as exc:
        return {'compound_id': row.get('compound_id', 'unknown'), 'score': math.nan, 'ligand_efficiency': math.nan, 'error': repr(exc)}

def load_jsonl(path):
    with gzip.open(path, 'rt') as handle:
        return [json.loads(line) for line in handle if line.strip()]

def write_scores(path, rows):
    fields = ['compound_id', 'target', 'smiles', 'inchikey', 'scaffold', 'mw', 'clogp', 'tpsa', 'qed', 'hbd', 'hba', 'rotb', 'heavy_atoms', 'iupac', 'mfcd', 'hit_id', 'supplier_id', 'alert', 'score', 'ligand_efficiency', 'error']
    with gzip.open(path, 'wt', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ligands', required=True)
    ap.add_argument('--receptor', required=True)
    ap.add_argument('--center', nargs=3, type=float, required=True)
    ap.add_argument('--size', nargs=3, type=float, required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--workers', type=int, default=32)
    ap.add_argument('--exhaustiveness', type=int, default=4)
    ap.add_argument('--redock-exhaustiveness', type=int, default=20)
    ap.add_argument('--top-n', type=int, default=400)
    ap.add_argument('--seed', type=int, default=20261020)
    args = ap.parse_args()
    ligands = load_jsonl(args.ligands)
    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    start = time.time()
    tasks = ((row, args.exhaustiveness, 1, False) for row in ligands)
    with mp.Pool(args.workers, initializer=init_worker, initargs=(args.receptor, args.center, args.size, args.seed)) as pool:
        stage1 = []
        for i, result in enumerate(pool.imap_unordered(dock_one, tasks, chunksize=4), start=1):
            stage1.append(result)
            if i % 500 == 0:
                print(json.dumps({'stage': 1, 'done': i, 'total': len(ligands), 'hours': round((time.time() - start) / 3600, 3)}), flush=True)
    stage1.sort(key=lambda x: float(x['score']) if not math.isnan(float(x['score'])) else 1000000000.0)
    write_scores(str(prefix) + '.stage1.tsv.gz', stage1)
    lookup = {row['compound_id']: row for row in ligands}
    top = [lookup[row['compound_id']] for row in stage1 if row.get('compound_id') in lookup][:args.top_n]
    tasks = ((row, args.redock_exhaustiveness, 10, True) for row in top)
    with mp.Pool(args.workers, initializer=init_worker, initargs=(args.receptor, args.center, args.size, args.seed + 1)) as pool:
        stage2 = []
        for i, result in enumerate(pool.imap_unordered(dock_one, tasks, chunksize=1), start=1):
            stage2.append(result)
            if i % 50 == 0:
                print(json.dumps({'stage': 2, 'done': i, 'total': len(top)}), flush=True)
    stage2.sort(key=lambda x: float(x['score']) if not math.isnan(float(x['score'])) else 1000000000.0)
    poses_path = str(prefix) + '.redock_poses.jsonl.gz'
    with gzip.open(poses_path, 'wt') as handle:
        for row in stage2:
            handle.write(json.dumps(row, separators=(',', ':')) + '\n')
    write_scores(str(prefix) + '.redock.tsv.gz', stage2)
    manifest = {'ligands': len(ligands), 'stage1_success': sum((not x['error'] for x in stage1)), 'redocked': len(stage2), 'elapsed_hours': (time.time() - start) / 3600, 'receptor': args.receptor, 'center': args.center, 'size': args.size, 'stage1_exhaustiveness': args.exhaustiveness, 'redock_exhaustiveness': args.redock_exhaustiveness, 'score_file': str(prefix) + '.stage1.tsv.gz', 'poses_file': poses_path}
    with open(str(prefix) + '.manifest.json', 'w') as handle:
        json.dump(manifest, handle, indent=2)
    print(json.dumps(manifest, indent=2))
if __name__ == '__main__':
    main()
