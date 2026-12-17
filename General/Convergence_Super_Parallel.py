from ase.build import fcc100 as fcc
from ase.calculators.vasp import Vasp
from ase.atoms import Atoms
import json
import os
import shutil
from argparse import ArgumentParser
from pathlib import Path
from typing import Any

def Arguments():
    parser = ArgumentParser(description="A paired down calculation script to parallelise DFT convergence")
    parser.add_argument("--el", type=str, required=True, help="Element symbol")
    parser.add_argument("--a", type=float, required=True, help="The lattice parameter in Angstroms")
    parser.add_argument("--magmom", nargs='*', type=float, help='The magnetic dipole moment setup of the cell (default:None)')
    parser.add_argument("--k_sample", nargs=3, type=int, help="The k-point sampling")
    parser.add_argument("--encut", type=int, help="Plane wave fermi energy cutoff")
    args = parser.parse_args()
    return args

def Cell(S:str, a:float, magmoms:list[float] | None = None) -> Atoms:
    '''
    Build the atomic lattice for convergence including magnetic moments.
    Currently: FCC100
    '''
    atoms = fcc(
        S,
        (2,2,15),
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

def Env():
    os.environ["VASP_PP_PATH"] = str(Path().home())
    os.chdir(Path(__file__).parent)
    return

def Calculation(cell: Atoms, ks:tuple, ecut: int) -> dict[str, Any]:
    symbol: str = cell[0].symbol
    calc_Dir = Path(__file__).parent.resolve() / f"{symbol}_k_{ks}"
    
    # Clear the path if anything already exists
    if calc_Dir.exists():
        for item in calc_Dir.iterdir():
            if item.is_dir():
                shutil.rmtree(item)
            else:
                item.unlink()
                pass
            pass
        pass

    magmom = cell.get_initial_magnetic_moments()

    #
    #   Switching between spin-polarised and unpolarised calculations
    #

    mag_param = {"lorbit": 0}

    if any(magmom):
        mag_param = {"lorbit": 11}
        pass

    calc = Vasp(
            prec="Accurate",
            xc='pbe',
            encut=ecut,
            kpts=ks,
            ibrion=2,
            nsw=100,
            isif=2,
            ispin=2,
            ismear=1,
            sigma=0.2,
            ediff=1e-6,
            gamma=True,
            ediffg = -1e-2,
            directory= calc_Dir, # pyright: ignore[reportArgumentType]
            **mag_param #type:ignore
            )

    cell.calc = calc
    results = {}

    results["e/atom"] = cell.get_potential_energy() / len(cell)
    results["magmoms"] = cell.get_magnetic_moments()
    lattice = cell.get_cell()
    results["lattice"] = lattice.array.tolist()
    return results

def main():
    args = Arguments()
    Env()
    atoms = Cell(args.el, args.a, args.magmom)
    results = Calculation(atoms, args.ks, args.encut)

    with open(f"{args.el}-CONV/[{args.ks}]OUT.JSON", "w") as f:
        json.dump(results, f)
        f.close()
        pass
    return

if __name__ == "__main__":
    main()
    pass