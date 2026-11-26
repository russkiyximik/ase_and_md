from ase import Atoms

atoms = Atoms('N2', positions=[[0,0,-1],[0,0,1]])

from ase.calculators.emt import EMT

calc = EMT()
atoms.calc = calc

# e = atoms.get_potential_energy()
# print('Energy', e) # in eV
# f = atoms.get_forces()
# print('Forces', f) # in eV/A

# print(EMT.implemented_properties) # i.e. energy, free_energy, etc.

# print(atoms.positions)
# atoms.positions[0, 2] += 0.1 # changes z-coord of atom 0 by +0.1A

step = 0.1 # in A
nsteps = int(6/step)

from ase.io.trajectory import Trajectory
with Trajectory('mytraj.traj', 'w') as traj:
    for i in range(nsteps):
        d = 0.5 + i * step
        atoms.positions[1, 2] = atoms.positions[0,2] + d

        e = atoms.get_potential_energy()
        f = atoms.get_forces()
        print('distance, energy', d, e)
        print('force', f)
        traj.write(atoms) # type: ignore


# Visualize
import matplotlib.pyplot as plt

energies = []
distances = []

from ase.io import iread
for atoms in iread('mytraj.traj'):
    energies.append(atoms.get_potential_energy())
    distances.append(atoms.positions[1, 2] - atoms.positions[0, 2])

ax = plt.gca()
ax.plot(distances, energies)
ax.set_xlabel('Distance [Å]')
ax.set_ylabel('Total energy [eV]')
plt.show()

print('Dissociation energy [eV]: ', energies[-1] - min(energies))