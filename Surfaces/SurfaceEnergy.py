from ase.build import fcc100, fcc110, fcc111, bcc100, bcc110, bcc111
from ase.atoms import Atoms
from ase.calculators.vasp import Vasp
import os
from pathlib import Path
from argparse import ArgumentParser
import shutil
from typing import Callable
import json

def Arguments():
    parser = ArgumentParser()
    parser.add_argument("--el", type=str, required=True, help="Chemical symbol of material")
    parser.add_argument("--a", type=float, required=True, help="Lattice constant of material")
    parser.add_argument('--magmom', nargs='*', type=float, help='The magnetic dipole moment setup of the cell (default:None)')
    args = parser.parse_args()
    return args

def Calculation(cell: Atoms) -> dict:

    ##### Adjust the commands as needed #########
    os.environ['VASP_PP_PATH'] = str(Path.home())
    os.environ['VASP_COMMAND'] = 'srun vasp_std'  
    os.environ['VASP_PP_VERSION'] = '54'
    ##############################################
    
    symbol: str = cell[0].symbol

    calc_Dir = Path(__file__).parent.resolve() / symbol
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

    magmom = Arguments().magmom or []
    mom_len = len(magmom)

    #
    #   Switching between spin-polarised and unpolarised calculations
    #

    if mom_len:
        magmoms = [x for x in magmom] * (len(cell)//mom_len)
        mag_param = {
            "magmoms": magmoms,
            "lorbit": 11
        }
        pass
    else:
        mag_param = {"lorbit": 0}
        pass

    calc = Vasp(
            prec="Accurate",
            xc='pbe',
            encut=650,
            kpts=tuple(6 for i in range(3)),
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
            kwargs=mag_param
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
    size = x,y,z = (2,2,20) # 80 atoms total
    n = x*y*z
    vacuum: float = 10

    SurfaceFunction: dict[str, dict[str, Callable[..., Atoms]]] = {
        "FCC": {
            "100": fcc100,
            "110": fcc110,
            "111": fcc111
        },
        "BCC": {
            "100": bcc100,
            "110": bcc110,
            "111": bcc111
        }
    }

    results: dict[str, dict[str, float]] = {}

    for struct in SurfaceFunction:
        for surf in struct:
            Function = SurfaceFunction[struct][surf]
            bulk = Function(args.el, size, args.a, None, True, True)
            surface = bulk.copy()
            surface.center(vacuum, 2)

            res_bulk = Calculation(bulk)
            res_surf = Calculation(surface)

            results[struct][surf] = n*(res_surf["e/atom"] - res_bulk["e/atom"])
            pass
        pass

    with open(f"{args.a}_SURFACE_N.JSON", "w") as f:
        json.dump(results, f)
        pass
    
    return

if __name__ == "__main__":
    main()
    pass