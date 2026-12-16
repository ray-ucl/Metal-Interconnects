from ase.build import fcc100 as fcc
from ase.calculators.vasp import Vasp
from ase.atoms import Atoms
import numpy as np
import os
from subprocess import run
import matplotlib.pyplot as plt
import shutil
from argparse import ArgumentParser
from pathlib import Path

def Arguments():
    parser = ArgumentParser()
    parser.add_argument("--el", type=str, required=True, help="Element symbol")
    parser.add_argument("--a", type=float, required=True, help="The lattice parameter in Angstroms")
    parser.add_argument('--magmom', nargs='*', type=float, help='The magnetic dipole moment setup of the cell (default:None)')
    args = parser.parse_args()
    return args

def Cell(S:str, a:float, magmoms:list[float] | None = None) -> Atoms:
    '''
    Build the atomic lattice for convergence including magnetic moments.
    Currently: FCC100
    '''
    atoms = fcc(
        S,
        (2,2,20),
        a,
        None,
        True,
        True,
    )

    if magmoms != None:
        if len(magmoms) != len(atoms):
            magmoms *= len(magmoms) // len(atoms)
            pass
        atoms.set_initial_magnetic_moments(magmoms)
        pass
    else:
        print("No initial magnetic setup")
    return atoms