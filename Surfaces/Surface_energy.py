from ase.build import bulk
from ase.build import add_adsorbate as adsorb
from ase.calculators.lammpsrun import LAMMPS
from ase.calculators.vasp import Vasp
from ase.calculators import calculator
import os
from argparse import ArgumentParser, Namespace
from pathlib import Path

def Arguments() -> Namespace:
    parser = ArgumentParser(description="Evaluate the surface energy for a 100 plane of a basic crystal")
    parser.add_argument("-element", type=str, required=True, help="The chemical symbol of the material")
    parser.add_argument("-calculator", type=str, required=True, help="The program used to calculate atomic energies", choices=("vasp", "lammps"))
    parser.add_argument("-pot", type=str, required=True, help="The path where the interatomic or pseudo potentials live")
    parser.add_argument("-np", type=int, default=1, help="How many cores to run the calculation on. More isn't always necessarily better.")
    args = parser.parse_args()
    return args

def InitialiseCalculator(program:str, procs:int, files: str | Path, **kwargs) -> calculator:
    calculators: dict = {
        "lammps": LAMMPS(
            verbose=True,
            **kwargs
        ),
        "vasp": Vasp(
            **kwargs
        )
    }

    
    return calculators[program]

def Main() -> None:
    args = Arguments()
    calc_params = (args.calculator, args.np, args.pot)
    atoms = bulk(args.element) # Bulk structure of element
    atoms *= (4, 4, 10) # Creating a 4x4x10 supercrystal, (160 atoms)
    atoms.set_pbc((True, True, True))

    # We have created a bulk crystal, now to make it into a slab with a surface
    slab = atoms.copy()
    slab.center(2, 10) # Add a 10 Angstrom vacuum above and below
    vacant = slab.copy()

    # Remove an atom from the bulk of the slab and place on top of the vacant slab
    i = len(vacant)//2
    del vacant[i]
    adsorb(vacant, args.element, 2, 'ontop')


    slab.calc = InitialiseCalculator(*calc_params)
    vacant.calc = InitialiseCalculator(*calc_params)

    vac_en = vacant.get_potential_energy() - slab.get_potential_energy()

    print(f"Vacancy formation energy for bulk {args.element}: {vac_en: .3e} eV")
    return