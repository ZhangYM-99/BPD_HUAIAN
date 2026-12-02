# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from pathlib import Path
import json
import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
root = Path(__file__).resolve().parents[1]
work = root / 'md' / 'FTH1_26500'
u = mda.Universe(str(work / 'md100.tpr'), str(work / 'md_center.xtc'))
lig = u.select_atoms('resname UNL LIG and not name H*')
hotspots = [17, 18, 22, 25, 77, 82, 85, 106]
key = [18, 22, 25, 85, 106]
groups = {r: u.select_atoms(f'protein and resid {r}') for r in hotspots}
assert groups[18].resnames[0] == 'ARG'
rows = []
for ts in u.trajectory[::10]:
    for r, atoms in groups.items():
        d = float(distance_array(atoms.positions, lig.positions, box=u.dimensions).min() / 10)
        rows.append(dict(time_ns=ts.time / 1000, resid=r, min_distance_nm=d, contact=d <= 0.45))
h = pd.DataFrame(rows)
h.to_csv(work / 'hotspot_contacts.csv', index=False)
df = pd.read_csv(work / 'trajectory_metrics.csv')
ret = h[h.resid.isin(key)].groupby('time_ns').contact.sum()
df['key_hotspots_retained'] = df.time_ns.map(ret)
df.to_csv(work / 'trajectory_metrics.csv', index=False)
s = json.loads((work / 'md_summary.json').read_text())
s['hotspot_contact_occupancy_percent'] = {str(k): float(v) for k, v in (h.groupby('resid').contact.mean() * 100).items()}
s['last_2ns_key_hotspots_mean'] = float(df[df.time_ns >= 98].key_hotspots_retained.mean())
s['hotspot_numbering_note'] = '8QU9 author residue = simulation residue + 5; R23 maps to simulation R18'
(work / 'md_summary.json').write_text(json.dumps(s, indent=2))
for f in ['md_summary.json', 'hotspot_contacts.csv', 'trajectory_metrics.csv']:
    (root / 'md' / 'analysis_100ns' / 'FTH1_26500' / f).write_bytes((work / f).read_bytes())
print(json.dumps(s, indent=2), flush=True)
