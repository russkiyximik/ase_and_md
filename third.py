import matplotlib.pyplot as plt

from ase import Atoms
from ase.visualize.plot import plot_atoms

atoms = Atoms('HOH', positions=[[0, 0, -1], [0, 1, 0], [0, 0, 1]])
atoms.center(vacuum=3.0)

fig, ax = plt.subplots()
plot_atoms(atoms, ax, rotation='10x,60y,0z')


from ase.calculators.emt import EMT

calc = EMT()
atoms.calc = calc

e_atoms = atoms.get_potential_energy()
print(e_atoms)

from ase.optimize import BFGS

opt = BFGS(atoms, trajectory='opt.traj', logfile='opt.log')
opt.run(fmax=0.05)

from ase.io import read
from ase.visualize import view

atoms = read('opt.traj', ':')
print(atoms[-1].get_angle(0, 1, 2))
print(atoms[-1].get_angle(2, 0, 1))
print(atoms[-1].get_angle(1, 2, 0))
view(atoms)

from ase.build.molecule import molecule
atoms = molecule('H2O', vacuum=3.0)

from ase.collections import g2
print(g2.names)
atoms = g2['CH3CH2OH']
view(atoms)
view(g2)