from math import sqrt
from ase import Atoms

a = 3.55
atoms = Atoms(
    'Ni4',
    cell = [sqrt(2) * a, sqrt(2) * a, 1.0, 90, 90, 120],
    pbc=(1,1,0),
    scaled_positions=[(0,0,0),(0.5,0,0),(0,0.5,0),(0.5,0.5,0)],
)
atoms.center(vacuum=5.0, axis=2)

from ase.visualize import view
atoms.write('slab.xyz')
# view(atoms)

import matplotlib.pyplot as plt
from ase.visualize.plot import plot_atoms
atoms_repeated = atoms.repeat((3,3,2))
fig, ax = plt.subplots()
plot_atoms(atoms_repeated, ax)
# view(atoms_repeated)


# add adatom
import numpy as np

h = 1.9
relative = (1/6,1/6,0.5)
absolute = np.dot(relative, atoms.cell) + (0,0,h)
atoms.append('Ag')
atoms.positions[-1] = absolute
# view(atoms)



# ni(111) & H2O

p = np.array(
    [
        [0.27802511, -0.07732213, 13.46649107],
        [0.91833251, -1.02565868, 13.41456626],
        [0.91865997, 0.87076761, 13.41228287],
        [1.85572027, 2.37336781, 13.56440907],
        [3.13987926, 2.3633134, 13.4327577],
        [1.77566079, 2.37150862, 14.66528237],
        [4.52240322, 2.35264513, 13.37435864],
        [5.16892729, 1.40357034, 13.42661052],
        [5.15567324, 3.30068395, 13.4305779],
        [6.10183518, -0.0738656, 13.27945071],
        [7.3856151, -0.07438536, 13.40814585],
        [6.01881192, -0.08627583, 12.1789428],
    ]
)
c = np.array([[8.490373, 0.0, 0.0], [0.0, 4.901919, 0.0], [0.0, 0.0, 26.93236]])
water = Atoms('4(OH2)', positions=p, cell=c, pbc=[1, 1, 0])
water.write('water.traj')

from ase.io import read
water = read('water.traj')
from ase.build import fcc111

slab = fcc111('Ni', size=[2, 4, 3], a=3.55, orthogonal=True)
water.cell = [water.cell[1, 1], water.cell[0, 0], 0.0] # type: ignore # rotating the water
water.rotate(90, 'z', center=(0, 0, 0)) # type: ignore
water.wrap() # type: ignore
water.set_cell(slab.cell, scale_atoms=True)
zmin = water.positions[:, 2].min()
zmax = slab.positions[:, 2].max()
water.positions += (0, 0, zmax - zmin + 1.5)

interface = slab + water
interface.center(vacuum=6, axis=2)
interface.write('NiH2O.traj')
view(interface)