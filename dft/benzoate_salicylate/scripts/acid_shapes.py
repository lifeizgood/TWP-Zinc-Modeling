"""Ten shapes of the free molecule from 2 ns in SPC/E water at 298 K, one every 0.2 ns, for the charge fit. As catechol_shapes.py.

  MOL=... python acid_shapes.py folder out.npz
"""
import sys
import numpy as np
import openmm as mm
from openmm import app, unit as u
from molecules import TYPES
folder, out = sys.argv[1:3]
prm, crd = app.AmberPrmtopFile(folder + '/system.prmtop'), app.AmberInpcrdFile(folder + '/system.rst7')
prm.topology.setPeriodicBoxVectors(crd.boxVectors)
s = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * u.nanometer, constraints=app.HBonds)
s.addForce(mm.MonteCarloBarostat(1.01325, 298.15, 50))
sim = app.Simulation(prm.topology, s, mm.LangevinMiddleIntegrator(298.15, 1., .004), mm.Platform.getPlatformByName('OpenCL'))
sim.context.setPositions(crd.positions)
sim.minimizeEnergy()
sim.step(50000)
x = []
for _ in range(10):
    sim.step(50000)
    copy = sim.context.getState(positions=True).getPositions()
    sim.minimizeEnergy(maxIterations=500)      # remove thermal bond stretching, water still around
    x.append(sim.context.getState(positions=True).getPositions(asNumpy=True).value_in_unit(u.angstrom)[:len(TYPES)])
    sim.context.setPositions(copy)
np.savez(out, x=np.array(x))
