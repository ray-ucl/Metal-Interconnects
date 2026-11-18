from ase.build import fcc100 as fcc
from ase.calculators.vasp import Vasp
from ase.atoms import Atoms
import numpy as np
from argparse import ArgumentParser
import os
from pathlib import Path
import matplotlib.pyplot as plt

def run_vasp(cell: Atoms, encut, kpoints, magmom:list):
    """Run VASP calculation with specified parameters."""
    cell_count = len(cell)
    if len(magmom) < cell_count:
        multiplier = cell_count // len(magmom)
        moments = magmom * multiplier
    else:
        moments = magmom
        pass
    lorbit = 0
    for mom in moments:
        if mom != 0:
            lorbit=11
            pass
        pass
    elements = set(cell.symbols)
    # Generate input files
    calc = Vasp(
        xc='pbe',
        encut=450,
        kpts=kpoints,
        ibrion=2,
        nsw=100,
        isif=2,
        ispin=2,
        magmom = moments,
        gamma=True,
        lorbit=lorbit,
        directory=Path(__file__).resolve().parent / "".join(elements)
        )

    copy = cell.copy()
    copy.calc = calc
    e = copy.get_potential_energy()  # Trigger the calculation
    if lorbit == 11:
        m = copy.get_magnetic_moments()
    else:
        m = [0] * cell_count
        pass
    return e, m

def main():
    parser = ArgumentParser(description="Run VASP calculations for KPOINT and plane wave convergence testing.")
    parser.add_argument('--element', type=str, required=True, help='Element symbol (e.g., Cu, Al)')
    parser.add_argument('--lattice_constant', type=float, required=True, help='Lattice constant in Angstroms')
    parser.add_argument('--magmom', nargs='*', type=float, required=True, help='The magnetic dipole moment setup of the cell')
    args = parser.parse_args()

    # Set environment variables for VASP
    os.environ['VASP_PP_PATH'] = str(Path.home())
    os.environ['VASP_COMMAND'] = 'srun vasp_std'  # Adjust the command as needed
    os.environ['VASP_PP_VERSION'] = '54'

    # Create the cell and energies list
    cell = fcc(args.element, size=(2, 2, 2), a=args.lattice_constant, orthogonal=True, periodic=True)
    energies = []
    moments = []

    # -------------------------------------------
    # Test for plane wave energy cutoff first
    # -------------------------------------------
    print("Running plane wave energy cutoff convergence...")
    for a in range(400, 1000, 50):
        kpoints = (8,8,8)
        print(f"\tEnergy cutoff of {a} eV...")
        e, m = run_vasp(cell, a, kpoints, args.magmom)
        energies.append(e)
        moments.append(m)
        print("\033[F\033[K", end="")
        print(f"\tEnergy cutoff of {a} eV... Done!")
        pass
    
    for i in range(len(energies)):
        j = i + 1
        if energies[j] - energies[i] < 0.1:
            encut = 400 + j*50
            print(f"Energy cutoff of {encut} predicted")
            continue
        pass

    # Graph the wave convergence behaviour

    x = range(1, len(energies)+1)
    y = [e - energies[-1] for e in energies]
    plt.bar(x, y)
    plt.xlabel('Cutoff (eV)')
    plt.ylabel('Energy Difference (ΔeV)')
    plt.title('Wave Cutoff Energy Convergence Test')
    plt.savefig(f'{args.element}_encut_convergence.png')
    energies = moments = [] # Emptying the energies, & momenta for the K-point convergence section

    
    # -------------------------------------------
    # Test KPoint convergence systematically
    # -------------------------------------------

    print("Running K-point sampling convergence...")
    for k in range(1, 12):  # KPOINTS from 1 to max-1
        kpoints = (k, k, k)  # Varying KPOINTS in the x, y, and z directions
        print(f"\tKPOINTS: {kpoints}...")
        e, m = run_vasp(cell, encut, kpoints, args.magmom)
        energies.append(e)
        moments.append(m)
        print("\033[F\033[K", end="")
        print(f"\tKPOINTS: {kpoints}... Done!")
        pass
    

    print("Magnetic moments:\n")
    for x in moments[-1]:
        print(f"\t{x: .4g} Bohr")
    # Graph the results
    x = range(1, len(energies)+1)
    y = [e - energies[-1] for e in energies]
    plt.bar(x[3:], y[3:])
    plt.xlabel('K-Points')
    plt.ylabel('Energy Difference (ΔeV)')
    plt.title('K-Point Convergence Test')
    plt.savefig(f'{args.element}_kpoint_convergence.png')
    
    return

if __name__ == "__main__":
    main()
    pass
    
