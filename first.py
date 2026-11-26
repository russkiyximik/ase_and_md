from ase import Atoms
from ase.build import add_adsorbate, fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.optimize import QuasiNewton

#z-coordinate of second nitrogen
d = 1.10
molecule = Atoms('2N', positions=[(0.0, 0.0, 0.0), (0.0,0.0,d)])
# Make a simple diatomic

slab = fcc111('Cu', size=(4, 4, 2), vacuum=10.0)
slab.calc = EMT()
molecule.calc = EMT()

e_slab = slab.get_potential_energy
e_N2 = molecule.get_potential_energy

h = 1.85
add_adsorbate(slab, molecule, h, 'ontop', offset=(2,2))

constraint = FixAtoms(mask=[a.symbol != 'N' for a in slab])
slab.set_constraint(constraint)

from ase.visualize import view
view(slab)

dyn = QuasiNewton(slab, trajectory='N2Cu.traj')
dyn.run(fmax=0.05) # in N?

# I-O

from ase.io import write, read

write('slab.xyz', slab) # writes after simulation (dyn.run)
slab_from_file = read('slab.xyz')

view(slab)

# Alternative visualization:

# import matplotlib.pyplot as plt

# from ase.visualize.plot import plot_atoms

# fig, ax = plt.subplots()
# plot_atoms(slab_from_file, ax)

from ase import units
from ase.md.verlet import VelocityVerlet

dyn = VelocityVerlet(molecule, timestep = 1.0 * units.fs)
for i in range(10):
    pot = molecule.get_potential_energy()
    kin = molecule.get_kinetic_energy()
    temp = molecule.get_temperature()
    print('%2d: %.5f eV, %.5f eV, %.5f eV' % (i, pot + kin, pot, kin))
    print('temp: %.2f K' % (temp))
    dyn.run(steps=20)