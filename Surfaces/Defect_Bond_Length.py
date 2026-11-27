import os
import numpy as np
from ase.build import fcc111 as fcc
from argparse import ArgumentParser
from ase.calculators.lammpsrun import LAMMPS
from ase.calculators.vasp import Vasp
