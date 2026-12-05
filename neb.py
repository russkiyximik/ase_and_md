from math import sqrt

import numpy as np

from ase import Atom, Atoms
from ase.visualize import view

a = 4.0614
b = a / sqrt(2)
h = b / 2


initial = Atoms(
    'Al2',
    positions=[(0, 0, 0), (a / 2, b / 2, -h)],
    cell=(a, b, 2 * h),
    pbc=(1, 1, 0),
)

initial *= (4, 4, 2)

initial.append(Atom('Al', (a / 2, b / 2, 3 * h))) # adds an Al atom
initial.center(vacuum=4.0, axis=2)

# view(initial)

final = initial.copy()

final.positions[-1, 1] += b
final.positions[-1, 0] += a

#visual final image
# fig, ax = plt.subplots()
# plot_atoms(final, ax, rotation=('-60x, 10y,0z'))
# view(final)

from ase.calculators.emt import EMT
from ase.constraints import FixAtoms

mask = initial.positions[:, 2] - min(initial.positions[:, 2]) < 1.5 * h
constraint = FixAtoms(mask=mask)
# print(mask)
# print("0 count:", (mask == 0).sum())
# print("1 count:", (mask == 1).sum())

initial.calc = EMT()
initial.set_constraint(constraint)
final.calc = EMT()
final.set_constraint(constraint)

from ase.optimize import QuasiNewton
QuasiNewton(initial).run(fmax=0.05)
QuasiNewton(final).run(fmax=0.05)

images = [initial] # optimized
for i in range(5):
    images.append(initial.copy()) # optimized
images.append(final) # optimized

for image in images:
    image.calc = EMT()
    image.set_constraint(constraint)

from ase.mep import NEB
neb = NEB(images)
neb.interpolate() # spreads it out between IS and FS

from ase.optimize import MDMin

minimizer = MDMin(neb)
minimizer.run(fmax=0.05)

import matplotlib.pyplot as plt
from ase.visualize.plot import plot_atoms
fig, axes = plt.subplots(1, len(images), figsize=(3 * len(images), 4))
for i, (image, ax) in enumerate(zip(images, axes)):
    plot_atoms(image, ax, rotation='-90x,90y,0z')
    ax.set_title(f'Image {i}')
fig.tight_layout()
fig.savefig('neb_images.png', dpi=300, bbox_inches='tight')
plt.close(fig)

#plot energy
potential_energies = [image.get_potential_energy() for image in images]

fig, ax = plt.subplots()
plt.plot(
    range(len(potential_energies)),
    potential_energies - potential_energies[0],
    marker='+',
)
plt.xlabel('Image number')
plt.ylabel('Potential energy (eV)')

diff = np.max(potential_energies) - potential_energies[0]
print(f'The energy barrier is {diff:.4f} eV.')

fig.tight_layout()
fig.savefig('neb_pes.png', dpi=300, bbox_inches='tight')
plt.close(fig)

from ase.io import write
write('neb_path.traj', images, format='traj')