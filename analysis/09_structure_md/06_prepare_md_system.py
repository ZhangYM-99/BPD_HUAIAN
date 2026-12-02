# Analysis: 09_structure_md
# Purpose: Structure preparation, docking or corrected 100 ns trajectory analysis; follow the version order in WORKFLOW.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Insertion after locating the original water index shifts it by one.
    # Add ligand to the final [ molecules ] table.

"""Build an explicit-solvent GROMACS protein-ligand system.

Protein parameters use AMBER99SB-ILDN/TIP3P. Ligand parameters are generated
with ACPYPE/GAFF2 and AM1-BCC charges.  The script deliberately separates the
ACPYPE atom types from the ligand molecule definition because GROMACS requires
new atom types to be declared before any molecule type.
"""
from __future__ import annotations
import argparse
import shutil
import subprocess
from pathlib import Path

def run(cmd, cwd: Path, stdin: str | None=None):
    print('+', ' '.join(map(str, cmd)), flush=True)
    subprocess.run([str(x) for x in cmd], cwd=cwd, input=stdin, text=True, check=True)

def split_acpype_itp(source: Path, atomtypes: Path, ligand: Path):
    lines = source.read_text().splitlines(keepends=True)
    starts = [i for i, line in enumerate(lines) if line.strip().lower() == '[ atomtypes ]']
    mol = [i for i, line in enumerate(lines) if line.strip().lower() == '[ moleculetype ]']
    if not mol:
        raise RuntimeError(f'No [ moleculetype ] in {source}')
    if starts:
        atomtypes.write_text(''.join(lines[starts[0]:mol[0]]))
        ligand.write_text(''.join(lines[:starts[0]] + lines[mol[0]:]))
    else:
        atomtypes.write_text('; ACPYPE file did not contain extra atom types\n')
        ligand.write_text(''.join(lines))

def combine_gro(protein: Path, ligand: Path, output: Path):
    p = protein.read_text().splitlines()
    l = ligand.read_text().splitlines()
    np, nl = (int(p[1]), int(l[1]))
    body = p[2:2 + np] + l[2:2 + nl]
    output.write_text('Protein-ligand complex\n' + f'{np + nl:5d}\n' + '\n'.join(body) + '\n' + p[2 + np] + '\n')

def modify_topology(top: Path):
    lines = top.read_text().splitlines(keepends=True)
    ff = next((i for i, x in enumerate(lines) if 'forcefield.itp' in x))
    water = next((i for i, x in enumerate(lines) if 'tip3p.itp' in x))
    lines.insert(ff + 1, '#include "LIG_atomtypes.itp"\n')
    lines.insert(water + 1, '#include "LIG.itp"\n')
    lines.append('LIG                 1\n')
    top.write_text(''.join(lines))

def make_index(gro: Path, ndx: Path):
    lines = gro.read_text().splitlines()
    n = int(lines[1])
    groups = {'System': [], 'Protein': [], 'LIG': [], 'Protein_LIG': [], 'Water_and_ions': []}
    solvent = {'SOL', 'NA', 'CL', 'K', 'MG', 'CA'}
    for idx, line in enumerate(lines[2:2 + n], 1):
        resname = line[5:10].strip()
        groups['System'].append(idx)
        if resname == 'LIG':
            groups['LIG'].append(idx)
            groups['Protein_LIG'].append(idx)
        elif resname in solvent:
            groups['Water_and_ions'].append(idx)
        else:
            groups['Protein'].append(idx)
            groups['Protein_LIG'].append(idx)
    with ndx.open('w') as out:
        for name, atoms in groups.items():
            out.write(f'[ {name} ]\n')
            for i in range(0, len(atoms), 15):
                out.write(' '.join(map(str, atoms[i:i + 15])) + '\n')

def write_mdp(work: Path, ns: float):
    mdps = {'ions.mdp': 'integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 50000\ncutoff-scheme = Verlet\nnstlist = 20\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = PME\npbc = xyz\n', 'minim.mdp': 'integrator = steep\nemtol = 1000.0\nemstep = 0.01\nnsteps = 50000\ncutoff-scheme = Verlet\nnstlist = 20\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = PME\npbc = xyz\n', 'nvt.mdp': 'define = -DPOSRES\nintegrator = md\ndt = 0.002\nnsteps = 50000\ncontinuation = no\nconstraint_algorithm = lincs\nconstraints = h-bonds\ncutoff-scheme = Verlet\nnstlist = 20\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = PME\ntcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau_t = 0.1 0.1\nref_t = 300 300\npcoupl = no\ngen_vel = yes\ngen_temp = 300\ngen_seed = -1\npbc = xyz\nnstenergy = 500\nnstlog = 500\nnstxout-compressed = 500\n', 'npt.mdp': 'define = -DPOSRES\nintegrator = md\ndt = 0.002\nnsteps = 50000\ncontinuation = yes\nconstraint_algorithm = lincs\nconstraints = h-bonds\ncutoff-scheme = Verlet\nnstlist = 20\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = PME\ntcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau_t = 0.1 0.1\nref_t = 300 300\npcoupl = Parrinello-Rahman\npcoupltype = isotropic\ntau_p = 2.0\nref_p = 1.0\ncompressibility = 4.5e-5\ngen_vel = no\npbc = xyz\nnstenergy = 500\nnstlog = 500\nnstxout-compressed = 500\n', 'md.mdp': f'integrator = md\ndt = 0.002\nnsteps = {int(ns * 500000)}\ncontinuation = yes\nconstraint_algorithm = lincs\nconstraints = h-bonds\ncutoff-scheme = Verlet\nnstlist = 20\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = PME\ntcoupl = V-rescale\ntc-grps = Protein_LIG Water_and_ions\ntau_t = 0.1 0.1\nref_t = 300 300\npcoupl = Parrinello-Rahman\npcoupltype = isotropic\ntau_p = 2.0\nref_p = 1.0\ncompressibility = 4.5e-5\ngen_vel = no\npbc = xyz\nnstenergy = 5000\nnstlog = 5000\nnstxout-compressed = 5000\ncompressed-x-grps = System\nenergygrps = Protein LIG\nDispCorr = EnerPres\n'}
    for name, text in mdps.items():
        (work / name).write_text(text)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--name', required=True)
    ap.add_argument('--protein', required=True)
    ap.add_argument('--pose', required=True)
    ap.add_argument('--out-root', required=True)
    ap.add_argument('--formal-charge', type=int, default=0)
    ap.add_argument('--ph', type=float, default=None, help='Optional OpenBabel pH-specific protonation before ACPYPE')
    ap.add_argument('--ns', type=float, default=10.0)
    ap.add_argument('--gmx', default='gmx')
    ap.add_argument('--obabel', default='obabel')
    ap.add_argument('--acpype', default='acpype')
    args = ap.parse_args()
    work = Path(args.out_root) / args.name
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    shutil.copy2(args.protein, work / 'protein_input.pdb')
    shutil.copy2(args.pose, work / 'ligand_pose.pdbqt')
    obcmd = [args.obabel, 'ligand_pose.pdbqt', '-O', 'ligand.mol2']
    if args.ph is not None:
        obcmd += ['-p', str(args.ph)]
    else:
        obcmd += ['-h']
    run(obcmd, work)
    run([args.acpype, '-i', 'ligand.mol2', '-b', 'LIG', '-c', 'bcc', '-n', str(args.formal_charge), '-a', 'gaff2'], work)
    acdir = work / 'LIG.acpype'
    if not acdir.exists():
        acdir = next(work.glob('*.acpype'))
    itp = next(acdir.glob('*_GMX.itp'))
    liggro = next(acdir.glob('*_GMX.gro'))
    split_acpype_itp(itp, work / 'LIG_atomtypes.itp', work / 'LIG.itp')
    shutil.copy2(liggro, work / 'LIG.gro')
    run([args.gmx, 'pdb2gmx', '-f', 'protein_input.pdb', '-o', 'protein.gro', '-p', 'topol.top', '-i', 'posre.itp', '-ff', 'amber99sb-ildn', '-water', 'tip3p', '-ignh'], work)
    combine_gro(work / 'protein.gro', work / 'LIG.gro', work / 'complex.gro')
    modify_topology(work / 'topol.top')
    write_mdp(work, args.ns)
    run([args.gmx, 'editconf', '-f', 'complex.gro', '-o', 'boxed.gro', '-c', '-d', '1.0', '-bt', 'dodecahedron'], work)
    run([args.gmx, 'solvate', '-cp', 'boxed.gro', '-cs', 'spc216.gro', '-o', 'solv.gro', '-p', 'topol.top'], work)
    run([args.gmx, 'grompp', '-f', 'ions.mdp', '-c', 'solv.gro', '-p', 'topol.top', '-o', 'ions.tpr', '-maxwarn', '2'], work)
    run([args.gmx, 'genion', '-s', 'ions.tpr', '-o', 'solv_ions.gro', '-p', 'topol.top', '-pname', 'NA', '-nname', 'CL', '-neutral', '-conc', '0.15'], work, 'SOL\n')
    make_index(work / 'solv_ions.gro', work / 'index.ndx')
    print(f'Prepared {args.name}: {work}')
if __name__ == '__main__':
    main()
