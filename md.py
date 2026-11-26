import matplotlib.pyplot as plt
import numpy as np

# choose one of the following implementations of EMT:
# included in ase
# from ase.calculators.emt import EMT
# faster performance
from ase.calculators.emt import EMT

from ase import units
from ase.cluster.cubic import FaceCenteredCubic as ClusterFCC
from ase.io.trajectory import Trajectory
from ase.lattice.cubic import FaceCenteredCubic as LatticeFCC
from ase.md.langevin import Langevin  # for later NPT simulations
from ase.md.velocitydistribution import (
    Stationary,
    ZeroRotation,
    thermalize_momenta,
)
from ase.md.verlet import VelocityVerlet
from ase.optimize import QuasiNewton
from ase.visualize.plot import plot_atoms
from ase.visualize import view

size = 10
atoms = LatticeFCC(
    directions=[[1,0,0],[0, 1, 0], [0, 0, 1]],
    symbol='Cu',
    size=(size, size, size),
    pbc=True,
)
# view(atoms)


atoms.calc = EMT()
thermalize_momenta(atoms, temperature_K=300) # sets initial T to 300K

timestep_fs = 5
T = 1500 # Kelvin
# dyn = VelocityVerlet(atoms, timestep_fs * units.fs) # Constant energy
dyn = Langevin(atoms, timestep=5 * units.fs, temperature_K=T, friction=0.02)

traj = Trajectory('fccCu_NPT.traj', 'w', atoms)
dyn.attach(traj.write, interval=100) # type: ignore

def printenergy(a):
    """
    Prints thermodynamical properties
    """
    epot = a.get_potential_energy()
    ekin = a.get_kinetic_energy()
    temp = a.get_temperature()
    print(
        f'Energy per atom: Epot ={epot:6.3f}eV  Ekin = {ekin:.3f}eV '
        f'(T={temp:.3f}K) Etot = {epot + ekin:.3f}eV'
    )

# print('running NVE simulation of fcc Cu')
# printenergy(atoms)
# # init lists to for energy vs time data
# # time_ps, epot, ekin = [], [], []
# time_ps, temperature = [], []
# mdind = 0
# steps_per_block = 10
# for i in range(100):
#     dyn.run(steps_per_block)
#     mdind += steps_per_block
#     # printenergy(atoms)
#     # save the energies of the current MD step
#     time_ps.append(mdind * timestep_fs / 1000.0)
#     temperature.append(atoms.get_temperature())
#     # epot.append(atoms.get_potential_energy())
#     # ekin.append(atoms.get_kinetic_energy())

# # etot = np.array(epot) + np.array(ekin)

# # Plot energies vs time
# fig, ax = plt.subplots(figsize=(6, 4))
# # ax.plot(time_ps, epot, label='Potential energy')
# # ax.plot(time_ps, ekin, label='Kinetic energy')
# # ax.plot(time_ps, etot, label='Total energy')
# ax.plot(time_ps, temperature)
# ax.set_xlabel('Time (ps)')
# # ax.set_ylabel('Energy (eV)')
# ax.set_ylabel('Temperature (K)')
# # ax.legend(loc='best')
# ax.grid(True, linewidth=0.5, alpha=0.5)
# plt.tight_layout()
# plt.show()



# Isolated particle MD

size = 4
atoms = ClusterFCC(
    'Cu',
    surfaces=[[1, 0, 0], [1, 1, 0], [1, 1, 1]],
    layers=(size, size, size),
    vacuum=4,
)
# asap3 requires a non-zero cell even if pbc are not applied
atoms.cell = [40] * 3
atoms.set_pbc(False)  # isolated cluster (explicit, for clarity)

# Describe the interatomic interactions with the Effective Medium Theory
atoms.calc = EMT()

# Quick relaxation of the cluster
qn = QuasiNewton(atoms)
qn.run(fmax=0.001, steps=10)

# Set the momenta corresponding to T=1200 K
thermalize_momenta(atoms, temperature_K=1200)
# Stationary(atoms)  # zero linear momentum
# ZeroRotation(atoms)  # zero angular momentum

# Run MD using the Velocity Verlet algorithm and save trajectory
dyn = VelocityVerlet(atoms, 5 * units.fs, trajectory='nanoparticleCu_NVE.traj')

print('running a NVE simulation of a Cu nanoparticle')
printenergy(atoms)
steps_per_block = 10
# for i in range(200):
#     dyn.run(steps_per_block)
#     printenergy(atoms)


# Makes it more realistic (?)
from ase.build.bulk import bulk
from ase.md.bussi import Bussi
from ase.md.velocitydistribution import Stationary, thermalize_momenta
from ase.units import fs

cu_fcc = bulk('Cu', 'fcc') * (2, 2, 2)
cu_fcc.calc = EMT()

# CSVR thermostat requires initial velocity.
thermalize_momenta(cu_fcc, temperature_K=1500)
Stationary(cu_fcc)

bussi_dyn = Bussi(cu_fcc, 1.0 * fs, temperature_K=1500, taut=50)

traj = Trajectory('bussi_md.traj', 'w', cu_fcc)
bussi_dyn.attach(traj.write, interval=10)

# It is possible to run the dynamics interactively,
# performing custom actions between steps.
for step in bussi_dyn.irun(100):
    print(
        f'Cumul. energy transfered to the thermostat'
        f' {bussi_dyn.transferred_energy} eV'
    )
traj.close()