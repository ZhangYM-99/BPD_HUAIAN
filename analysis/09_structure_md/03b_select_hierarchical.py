# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Select a balanced docking tranche from the 3D-prepared target libraries."""
from __future__ import annotations
import argparse
import gzip
import json

def desirability(row):
    return float(row['qed']) - abs(float(row['mw']) - 350) / 1200 - abs(float(row['clogp']) - 2.5) / 30 - abs(float(row['tpsa']) - 80) / 700

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--n-local', type=int, default=1500)
    ap.add_argument('--n-drugcentral', type=int, default=1500)
    args = ap.parse_args()
    with gzip.open(args.input, 'rt') as handle:
        rows = [json.loads(line) for line in handle if line.strip()]
    drugs = sorted((x for x in rows if x.get('supplier_id') == 'DrugCentral'), key=desirability, reverse=True)[:args.n_drugcentral]
    local = sorted((x for x in rows if x.get('supplier_id') != 'DrugCentral' and x.get('compound_id') != 'CONTROL_3HAA'), key=desirability, reverse=True)[:args.n_local]
    controls = [x for x in rows if x.get('compound_id') == 'CONTROL_3HAA']
    selected = drugs + local + controls
    with gzip.open(args.output, 'wt') as handle:
        for row in selected:
            handle.write(json.dumps(row, separators=(',', ':')) + '\n')
    print(json.dumps({'input': len(rows), 'drugcentral': len(drugs), 'local': len(local), 'controls': len(controls), 'selected': len(selected), 'output': args.output}, indent=2))
if __name__ == '__main__':
    main()
