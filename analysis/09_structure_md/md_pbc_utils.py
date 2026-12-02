# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):


"""Reconstruct molecules and select the ligand image nearest the protein.

Uses the actual triclinic cell and does not suppress real ligand diffusion.
"""
import numpy as np
from MDAnalysis.lib.distances import minimize_vectors

def reconstruct_complex(u):
    protein = u.select_atoms('protein')
    ligand = u.select_atoms('resname LIG UNL')
    if not len(ligand):
        raise ValueError('Empty ligand selection; refusing to analyse')
    protein.unwrap(compound='fragments', reference=None, inplace=True)
    ligand.unwrap(compound='fragments', reference=None, inplace=True)
    delta = ligand.center_of_geometry() - protein.center_of_geometry()
    nearest = minimize_vectors(np.asarray([delta]), u.dimensions)[0]
    ligand.translate(nearest - delta)
