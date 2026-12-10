from ase.build import fcc100 as fcc, bcc100 as bcc, add_adsorbate as adsorb
from ase.atoms import Atoms
from ase.calculators.vasp import Vasp
import os
from pathlib import Path
from argparse import ArgumentParser
import shutil

def Arguments():
    parser = ArgumentParser()
    parser.add_argument("--el", type=str, required=True, help="Chemical symbol of material")
    parser.add_argument("--a", type=float, required=True, help="Lattice constant of material")
    parser.add_argument('--magmom', nargs='*', type=float, help='The magnetic dipole moment setup of the cell (default:None)')
    args = parser.parse_args()
    return args

def Calculation(cell: Atoms) -> dict:

    ## Adjust the commands as needed #########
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

def main() -> None:
    args = Arguments()
    size = x,y,z = (2,2,20) # 80 atoms total
    vacuum: float = 10

    cell_fcc = fcc(args.el, size, args.a, None, True, True)
    cell_bcc = bcc(args.el, size, args.a, None, True, True)

    vac_fcc = cell_fcc.copy()
    vac_bcc = cell_bcc.copy()

    del vac_bcc[x*y*3]
    del vac_fcc[x*y*3]

    adsorb(vac_fcc, args.el, 2, "bridge")
    adsorb(vac_bcc, args.el, 2, "bridge")

    cells = [cell_bcc, cell_fcc, vac_bcc, vac_fcc]
    results = {}

    for i,k in enumerate(cells):
        k.center(vacuum, 2)
        results[i] = Calculation(k)
        pass

    print(r"Vacancy Formation Energy:")
    print(f"\tFCC: {(results[3] - results[1])*x*y*z: .3f} eV")
    print(f"\tBCC: {(results[2] - results[0])*x*y*z: .3f} eV")
    return

if __name__ == "__main__":
    main()
    pass