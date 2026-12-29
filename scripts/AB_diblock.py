"""This is a code to simulate diblocks
This is written to run in a laptop or cpu as .py.
"""
"""Original code  from:  MCP , JJKK 
modified  by: MJ
code written for hoomd4

hoomd4 : Snapshot --> Frame
hoomd4 :  hoomd.md.methods.NVE -->hoomd.md.methods.ConstantVolume
"""
'''This version edited  on 23/09/24'''


###########
# Imports #
###########
import sys
import numpy
import os
import gsd.hoomd
import hoomd
import hoomd.md
import hoomd.data
import subprocess
import itertools
#############
# Arguments #
#############
N_A = int(sys.argv[1])
N_B = int(sys.argv[2])
ADiff = float(sys.argv[3])
BoxLengthx = float(sys.argv[4]) # the box is assumed to be a cube here. the length of the box is given . how are the box size normalised
BoxLengthy = float(sys.argv[5])
BoxLengthz = float(sys.argv[6])

if len(sys.argv) > 8:
    RandomSeed = int(sys.argv[7])
    GPUID = int(sys.argv[8])
else:
    RandomSeed = 12345
    GPUID = 0

RCut = 1.0



Name = "A_{}_B_{}_Adiff_{}_lx_{}_ly_{}_lz_{}_randomseed_{}".format(N_A,N_B,ADiff,BoxLengthx, BoxLengthy, BoxLengthz,RandomSeed)


outputdir = "A_{}_B_{}/L_{}".format(N_A,N_B,int(BoxLengthx))
if not os.path.exists(outputdir):
    
    os.makedirs(outputdir)

numpy.random.seed(seed = RandomSeed)

#############################
# Set up the initial system #
#############################
# Estimate number of beads in the simulation
Density = 3.0
NumberOfBeads = Density * BoxLengthx*BoxLengthy*BoxLengthz
BeadsPerMolecule  = N_A+ N_B # this is a linear chain  A_L,A_S. B
NumberOfMolecules = int(NumberOfBeads / float(BeadsPerMolecule))

sys.stdout.write('Simulating {} beads in {} molecules.\n'.format(NumberOfMolecules * BeadsPerMolecule, NumberOfMolecules))

# Initialize the snapshot
InitialSnapshot = gsd.hoomd.Frame()

InitialSnapshot.particles.N       = int(NumberOfMolecules * BeadsPerMolecule)
InitialSnapshot.configuration.box = [BoxLengthx, BoxLengthy, BoxLengthz, 0.0, 0.0, 0.0]
InitialSnapshot.particles.types   = ['A', 'B']

# Arrays for storing particle info
ParticlePositions = []
ParticleTypes     = []
Bonds             = []


# Positions
#Particle of type A in AL
for i in range(NumberOfMolecules):

	for j in range(N_A):
		x = numpy.random.random() * BoxLengthx - 0.5 * BoxLengthx
		y = numpy.random.random() * BoxLengthy - 0.5 * BoxLengthy
		z = numpy.random.random() * BoxLengthz - 0.5 * BoxLengthz

		# Add to array
		ParticlePositions.append([x, y, z])
		ParticleTypes.append(0)

	# Particle type B
	for j in range(N_B):
		x = numpy.random.random() * BoxLengthx - 0.5 * BoxLengthx
		y = numpy.random.random() * BoxLengthy - 0.5 * BoxLengthy
		z = numpy.random.random() * BoxLengthz - 0.5 * BoxLengthz

		# Add to array
		ParticlePositions.append([x, y, z])
		ParticleTypes.append(1)

#print(ParticleTypes)    


			
# Construct snapshot of particle positions
InitialSnapshot.particles.position = ParticlePositions
InitialSnapshot.particles.typeid   = ParticleTypes



# Add bonds to each molecule
for i in range(NumberOfMolecules):    
    for j in range(BeadsPerMolecule-1): 
                
                Bonds.append([i*BeadsPerMolecule+j, i*BeadsPerMolecule+j+ 1])
                #print("i:",i,"j:",j)
# Add bonds to snapshot
NumberOfBonds = NumberOfMolecules * (BeadsPerMolecule - 1)

HarmonicBond = hoomd.md.bond.Harmonic()
HarmonicBond.params['polymer'] = dict(k = 4.0, r0 = 0.88)

InitialSnapshot.bonds.N      = NumberOfBonds
InitialSnapshot.bonds.types  = ['polymer']
InitialSnapshot.bonds.typeid = [0] * NumberOfBonds
InitialSnapshot.bonds.group  = Bonds

# Add points to simulation
InitialSnapshot.particles.position = ParticlePositions
InitialSnapshot.particles.typeid   = ParticleTypes
InitialSnapshot.particles.N        = int(NumberOfMolecules * BeadsPerMolecule)
InitialSnapshot.particles.types    = ['A', 'B']

#########################
# Initialize simulation #
#########################
#Device = hoomd.device.auto_select()
Device = hoomd.device.GPU([GPUID])

sys.stdout.write("HooMD is running on {} with ID .\n".format(Device))

Simulation = hoomd.Simulation(device = Device, seed = RandomSeed)
Simulation.create_state_from_snapshot(InitialSnapshot)

# Output
#hoomd.write.GSD.write(state = Simulation.state, filename = Name + 'InitialConfiguration.gsd', mode = 'wb')

sys.stdout.write("Initial set up done.\n")

########################
# Interaction settings #
########################
NeighborList = hoomd.md.nlist.Cell(buffer = 0.0)
DPDPotential = hoomd.md.pair.DPD(nlist = NeighborList, kT = 1.0, default_r_cut = RCut)

###################
# Set up printing #
###################
Logger = hoomd.logging.Logger(categories = ['scalar', 'string'])
Logger.add(Simulation, quantities = ['timestep', 'tps'])
Logger += DPDPotential

Printer = hoomd.write.Table(trigger = hoomd.trigger.Periodic(period = int(1e4)), logger = Logger)
Simulation.operations.writers.append(Printer)

##################
# Warm-up set up #
##################
WarmUpSteps = 1e6
AWarmup     = 25.0
DPDGamma    = 4.5

DPDPotential.params[('A', 'A')] = dict(A = AWarmup, gamma = DPDGamma)
DPDPotential.params[('B', 'B')] = dict(A = AWarmup, gamma = DPDGamma)

DPDPotential.params[('A', 'B')] = dict(A = AWarmup, gamma = DPDGamma)

# Integrator
Integrator = hoomd.md.Integrator(dt = 0.02)
Integrator.forces.append(DPDPotential)
Integrator.forces.append(HarmonicBond)

NVE = hoomd.md.methods.NVE(filter = hoomd.filter.Type(['A', 'B']))
#NVE = hoomd.md.methods.ConstantVolume(filter = hoomd.filter.Type(['A', 'B']))
Integrator.methods.append(NVE)

Simulation.operations.integrator = Integrator


# First equilibration
#Simulation.state.thermalize_particle_momenta(filter = hoomd.filter.All(), kT = 1.0)
Simulation.run(int(0.1 * WarmUpSteps))

#Output
#hoomd.write.GSD.write(state = Simulation.state, filename = Name + 'AfterFirstWarmUp.gsd', mode = 'wb')

# Second equilibration
Simulation.operations.integrator.methods[0].limit = None
Simulation.run(int(0.9 * WarmUpSteps))

# Output
#hoomd.write.GSD.write(state = Simulation.state, filename = Name + 'AfterSecondWarmUp.gsd', mode = 'wb')

sys.stdout.write("Warm-up done.\n")

######################
# Force-field set up #
######################
ASame = 25.0
DPDPotential.params[('A', 'A')] = dict(A =  ASame, gamma = DPDGamma)
DPDPotential.params[('B', 'B')] = dict(A =  ASame, gamma = DPDGamma)
#######################
# Run main trajectory #
#######################
SimulationSteps = 10e6

#GSDWriter = hoomd.write.GSD(filename = Name + "Trajectory.gsd", trigger = hoomd.trigger.Periodic(int(1e4)), mode = 'wb', filter = hoomd.filter.All())
           
#Simulation.operations.writers.append(GSDWriter)

DPDPotential.params[('A', 'B')] = dict(A = ADiff, gamma = DPDGamma)
Simulation.run(SimulationSteps)

sys.stdout.write("Main simulation done.\n")

####################
# Final Trajectory #
####################
DPDPotential.params[('A', 'B')] = dict(A = ADiff, gamma = DPDGamma)

FinalSimulationSteps = 1e3

Simulation.operations.writers.clear()

Final_trajectory_file = os.path.join(outputdir, Name + "FinalTrajectory.gsd")

GSDWriter = hoomd.write.GSD(filename = Final_trajectory_file, trigger = hoomd.trigger.Periodic(int(1e1)), mode = 'wb', filter = hoomd.filter.All())

Simulation.operations.writers.append(GSDWriter)

Simulation.run(FinalSimulationSteps)

###################
# Final structure #
###################
#hoomd.write.GSD.write(state = Simulation.state, filename = Name + 'FinalStructure.gsd', mode = 'wb')

sys.stdout.write("Final simulation done.\n")
