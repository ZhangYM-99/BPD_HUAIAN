# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
root = Path(__file__).resolve().parents[1]
dest = root / 'md' / 'analysis_100ns'
names = ['ICAM1_326782', 'FTH1_26500', 'FTH1_3HAA']
summaries = [json.loads((dest / n / 'md_summary.json').read_text()) for n in names]
(dest / 'md_summary_all.json').write_text(json.dumps(summaries, indent=2))
fig, axes = plt.subplots(3, 3, figsize=(15, 11), constrained_layout=True)
for row, n in enumerate(names):
    work = dest / n
    z = pd.read_csv(work / 'trajectory_metrics.csv')
    h = pd.read_csv(work / 'hotspot_contacts.csv')
    ax = axes[row, 0]
    ax.plot(z.time_ns, z.backbone_rmsd_nm, label='Backbone', lw=1)
    ax.plot(z.time_ns, z.ligand_rmsd_nm, label='Ligand', lw=1)
    ax.set(title=n, xlabel='Time (ns)', ylabel='RMSD (nm)')
    ax.legend(frameon=False)
    ax = axes[row, 1]
    ax.plot(z.time_ns, z.minimum_protein_ligand_distance_nm, lw=1)
    ax.axhline(0.45, color='gray', ls='--')
    ax.set(xlabel='Time (ns)', ylabel='Minimum heavy-atom distance (nm)')
    ax = axes[row, 2]
    occ = h.groupby('resid').contact.mean() * 100
    ax.bar(occ.index.astype(str), occ.values, color=['#2F6FB0', '#D6534D', '#2A9D6F'][row])
    ax.set(xlabel='Simulation residue number', ylabel='Contact occupancy (%)', ylim=(0, 105))
fig.suptitle('PBC-corrected 100-ns stability and contact validation', fontsize=16)
fig.savefig(dest / 'Figure_MD_validation.png', dpi=300)
fig.savefig(dest / 'Figure_MD_validation.pdf')
plt.close(fig)
(dest / 'CORRECTIONS_README.txt').write_text('Use corrected 100-ns results and MD_100ns_interpretation_CN.md.\nThe analysis_5ns directory and legacy screening report are historical records.\nFTH1-26500 author numbering = simulation numbering + 5; 3-HAA + 4.\nInvalid all-zero interaction-energy outputs have been excluded.\n')
print('Consistent aggregate JSON and validation figures saved')
