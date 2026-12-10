from ase.build import bulk
from ase.calculators.vasp import Vasp
from ase.atoms import Atoms
import shutil
from argparse import ArgumentParser
import os
from pathlib import Path
import json

def Arguments():
    parser = ArgumentParser(description="Calculate specific bulk properties of a pristine crystal")
    parser.add_argument("--el", type=str, required=True, help="Element symbol")
    parser.add_argument("--a", type=float, required=True, help="The lattice parameter in Angstroms")
    parser.add_argument("--np", type=int, required=False, default=8, help="How many cores to use\nWill require tinkering! (default:8 or MAX)")
    parser.add_argument('--magmom', nargs='*', type=float, help='The magnetic dipole moment setup of the cell (default:None)')
    args = parser.parse_args()
    return args

def Calculation(cell: Atoms) -> dict:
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
            **mag_param #type:ignore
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
    # Set environment variables for VASP
    os.environ['VASP_PP_PATH'] = str(Path.home())
    os.environ['VASP_COMMAND'] = 'srun vasp_std'  # Adjust the command as needed
    os.environ['VASP_PP_VERSION'] = '54'

    params = {
        "name": args.el,
        "a": args.a
    }

    size = tuple(2 for i in range(3))
    atoms_fcc = bulk(crystalstructure="fcc", **params) * size
    atoms_bcc = bulk(crystalstructure="bcc",**params) * size
    atoms_hcp = bulk(crystalstructure="hcp", **params) * size

    fcc_res = Calculation(atoms_fcc)
    bcc_res = Calculation(atoms_bcc)
    hcp_res = Calculation(atoms_hcp)

    results = {}

    results["LAT_FCC"] = fcc_res["lattice"]
    results["LAT_BCC"] = bcc_res["lattice"]
    results["LAT_HCP"] = hcp_res["lattice"]
    results["E_FCC/atom"] = fcc_res["e/atom"]
    results["E_BCC/atom"] = bcc_res["e/atom"]
    results["E_HCP/atom"] = hcp_res["e/atom"]

    with open(f"{args.el}_data.JSON", "w") as f:
        json.dump(results, f)
        pass
    return

if __name__ == "__main__":
    main()
    pass