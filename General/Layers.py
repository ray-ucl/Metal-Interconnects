"""
What defines bulk? How far from a surface must you go such that energies no longer vary greatly?
"""
from ase.build import fcc100 as fcc
from ase.calculators.lammpsrun import LAMMPS
import os
from pathlib import Path
import matplotlib.pyplot as plt


def main():
    pp_dir = Path().home().resolve()
    os.environ["ASE_LAMMPSRUN_COMMAND"] = "lmp -k on -t 16 -sf kk"
    
    
    e = []


    for h in range(7, 20):
        cell = fcc(
            "Cu",
            (2,2,h),
            3.615,
            None,
            True,
            True
        )

        slab = cell.copy()
        slab.center(10, 2)

        slab.calc = LAMMPS(
            params = {
                "pair_style": "meam",
                "pair_coeff": [f"* * {pp_dir}/library.meam Cu {pp_dir}/Cu.meam Cu"]
            }
        )

        cell.calc = LAMMPS(
            params = {
                "pair_style": "meam",
                "pair_coeff": [f"* * {pp_dir}/library.meam Cu {pp_dir}/Cu.meam Cu"]
            }
        )

        e.append(slab.get_potential_energy() - cell.get_potential_energy())
        pass

    plt.bar(range(7,20), [e[-1] - y for y in e])
    plt.ylabel(r"$\Delta E$, eV")
    plt.xlabel("Total layers, n")
    plt.title("Surface Energy vs. Slab Thickness")
    plt.savefig("graph.png")
    return

if __name__ == "__main__":
    main()
    pass