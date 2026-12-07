from ase.build import bulk
from ase.atoms import Atoms
from ase.build import add_adsorbate as adsorb
from ase.calculators.lammpsrun import LAMMPS
from ase.calculators.vasp import Vasp
from ase.calculators.calculator import Calculator
import os
from argparse import ArgumentParser, Namespace
from pathlib import Path

def Arguments() -> Namespace:
    parser = ArgumentParser(description="Evaluate the surface energy for a 100 plane of a basic crystal")
    parser.add_argument("-element", type=str, required=True, help="The chemical symbol of the material")
    parser.add_argument("-calculator", type=str, required=True, help="Level of theory to execute calculations", choices=("DFT", "MEAM"))
    parser.add_argument("-pot", type=str, required=True, help="The path where the interatomic or pseudo- potentials live")
    parser.add_argument("-np", type=int, default=1, help="How many cores to run the calculation on. More isn't always necessarily better.")
    args = parser.parse_args()
    return args

def InitialiseCalculator(cell: Atoms, files: str | Path, program:str, procs:int, **kwargs) -> Calculator:
    elements = sorted(set(cell.symbols))
    calculators: dict = {
        "MEAM": LAMMPS(
            verbose=True,
            params = {
                "pair_style": "meam",
                "pair_coeff": [f"* * {files}/library.meam {' '.join(elements)} {files}/{''.join(elements)}.meam {' '.join(elements)}"]
            },
            kwargs=kwargs
        ),
        "DFT": Vasp(
            xc='pbe',
            encut=500,
            kpts=(5,5,5),
            ibrion=2,
            nsw=100,
            isif=2,
            ispin=2,
            ismear=1,
            sigma=0.2,
            ediff=1e-6,
            gamma=True,
            kwargs=kwargs
        )
    }

    os.environ["ASE_LAMMPSRUN_COMMAND"] = f"srun lmp"
    os.environ['VASP_PP_PATH'] = str(files)
    os.environ['VASP_COMMAND'] = 'srun vasp_std'  # Adjust the command as needed
    os.environ['VASP_PP_VERSION'] = '54'
    return calculators[program]

def Main() -> None:
    args = Arguments()
    calc_params = (args.pot, args.calculator, args.np)
    dft_params = {
        "encut": 500,
        "kpts": (7 for i in range(3))
    }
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


    slab.calc = InitialiseCalculator(slab, *calc_params)
    vacant.calc = InitialiseCalculator(vacant, *calc_params)

    vac_en = vacant.get_potential_energy() - slab.get_potential_energy()

    print(f"Vacancy formation energy for bulk {args.element}: {vac_en: .3e} eV")
    return