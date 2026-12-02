# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


import json
from pathlib import Path
import shutil
import MDAnalysis as mda
from md_pbc_utils import reconstruct_complex
from MDAnalysis.lib.distances import distance_array
root = Path(__file__).resolve().parents[1]
audit = []
for name in ('ICAM1_326782', 'FTH1_26500', 'FTH1_3HAA'):
    work = root / 'md' / name
    u = mda.Universe(str(work / 'md100.tpr'), str(work / 'md_center.xtc'))
    pro = u.select_atoms('protein')
    lig = u.select_atoms('resname UNL LIG')
    assert len(lig) > 0, 'Ligand absent from simulation topology'
    groups = {'System': u.atoms, 'Protein': pro, 'LIG': lig, 'Protein_LIG': pro + lig, 'Water_and_ions': u.select_atoms('not protein and not resname UNL LIG')}
    old = work / 'index.ndx'
    backup = work / 'index_before_ligand_correction.ndx'
    if not backup.exists():
        shutil.copy2(old, backup)
    with old.open('w') as f:
        for label, atoms in groups.items():
            f.write(f'[ {label} ]\n')
            nums = atoms.indices + 1
            for start in range(0, len(nums), 15):
                f.write(' '.join(map(str, nums[start:start + 15])) + '\n')
    for idx in [0, len(u.trajectory) // 2, len(u.trajectory) - 1]:
        ts = u.trajectory[idx]
        raw = float(distance_array(pro.positions, lig.positions).min() / 10)
        periodic = float(distance_array(pro.positions, lig.positions, box=u.dimensions).min() / 10)
        reconstruct_complex(u)
        fixed = float(distance_array(pro.positions, lig.positions).min() / 10)
        audit.append(dict(system=name, time_ns=ts.time / 1000, ligand_atoms=len(lig), raw_min_distance_nm=raw, periodic_min_distance_nm=periodic, reconstructed_min_distance_nm=fixed))
(root / 'reports' / 'analysis_index_pbc_audit.json').write_text(json.dumps(audit, indent=2))
print(json.dumps(audit, indent=2))
