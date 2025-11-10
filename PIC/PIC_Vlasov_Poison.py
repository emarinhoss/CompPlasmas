# -*- coding: utf-8 -*-
"""
1D Electrostatic Particle-in-Cell (PIC) Code
=============================================

Solves the 1D Vlasov-Poisson system for collisionless plasma:
  df/dt + v·∇f + (q/m)E·∇_v f = 0    (Vlasov equation)
  ∇·E = ρ                              (Gauss's law)
  ∇²φ = -ρ,  E = -∇φ                  (Poisson equation)

Algorithm (Electrostatic PIC cycle):
------------------------------------
1. Particle weighting: map particle charges to grid (particle → grid)
2. Field solve: compute electric field from charge density (FFT Poisson solver)
3. Field weighting: interpolate field to particle positions (grid → particle)
4. Particle push: update particle velocities and positions using E-field
5. Apply boundary conditions (periodic)
6. Track energy conservation (kinetic + field energy)

This code can be used to study:
- Landau damping
- Two-stream instability
- Plasma oscillations
- Numerical heating effects

Created on Thu Apr  4 18:41:51 2013
@author: sousae
"""
from math import *
from auxiliary_functions import *
from pylab import *
from numpy import *


####################################################################
###                   SIMULATION PARAMETERS                      ###
####################################################################

# Spatial domain configuration
xlower = -pi        # Lower boundary (periodic domain)
xupper = pi         # Upper boundary
Ngrid  = 32         # Number of grid points

# Velocity space limits (for plotting only)
vlower = -5.
vupper =  5.

# Particle configuration
N = 64              # Number of simulation particles

# Physical parameters (normalized units)
m = 1.0             # Particle mass
q = 1.0             # Particle charge

# Initial condition parameters
fwhm = 2.           # Full width at half maximum (for Gaussian initial conditions)

# Time integration
Tend = 20.*pi       # Final simulation time
nsteps = 200        # Number of time steps

# Numerical scheme
order = 1           # Particle weighting order: 0=NGP, 1=CIC (linear)

####################################################################
###                    INITIALIZATION                            ###
####################################################################

# Create spatial grid
grid = createGrid(xlower, xupper, Ngrid)

# Initialize particle positions
# Uniform distribution in space for both positive and negative charges
dum = linspace(xlower, xupper, N+2)
pos = dum[1:1+N]    # Positive charge positions
neg = dum[1:1+N]    # Negative charge positions (background, stationary)

# Initialize particle velocities
# Sinusoidal perturbation to excite plasma wave (for Landau damping)
vel = SinosoidalVel(0.005, pos, 0.0)

# Alternative initialization options (commented out):
# 1. Random Gaussian velocity distribution:
#    stdev = fwhm/(2.*sqrt(2.*log(2.)))
#    pos, vel = Initialization(N, grid, stdev)
#
# 2. Two-stream instability setup:
#    vel1 = speed*ones(N) + SinosoidalVel(delta, pos1, 0.0)
#    vel2 = -speed*ones(N) + SinosoidalVel(delta, pos1, pi)
#    vel = concatenate((vel1,vel2))

# Optional: Plot initial velocity distribution
# VelocityHistogram(vel, N, Tend)

####################################################################
###                   TIME STEPPING SETUP                        ###
####################################################################

# Time step and history arrays
dt = Tend / nsteps
time = linspace(0, Tend, nsteps)
KE = zeros(nsteps)  # Kinetic energy history
EE = zeros(nsteps)  # Electric field energy history

# Plot initial conditions (phase space)
CreatePosVelPlot(pos, vel, zeros(Ngrid), zeros(Ngrid), 0,
                 grid.xlower, grid.xupper, vlower, vupper)
clf()

# Weight stationary background charge (negative charges at fixed positions)
if order == 1:
    rho_n = firstOrderParticle(neg, grid)
else:
    rho_n = zerothOrderParticle(neg, grid)

####################################################################
###                   MAIN TIME-STEPPING LOOP                    ###
####################################################################
"""
Standard Electrostatic PIC Algorithm:

Each time step follows this sequence:
1. Particle → Grid:   Weight charges to grid points
2. Grid:              Solve for electric field from charge density
3. Grid → Particle:   Interpolate field to particle positions
4. Particle update:   Push particles using E-field (v = v + qE/m * dt)
5. Boundary:          Apply periodic boundary conditions
6. Diagnostics:       Track energy conservation
"""

for n in range(0, nsteps):

    # Step 1: Particle Weighting (Scatter: particle → grid)
    # Map moving positive charges to grid
    if order == 1:
        rho_p = firstOrderParticle(pos, grid)  # CIC (linear) weighting
    else:
        rho_p = zerothOrderParticle(pos, grid)  # NGP weighting

    # Net charge density (positive - negative background)
    rho = -rho_p + rho_n

    # Step 2: Field Solve
    # Solve Poisson equation: ∇²φ = -ρ, E = -∇φ using FFT
    Exj = EfieldSolve(rho, grid)

    # Step 3: Field Weighting (Gather: grid → particle)
    # Interpolate electric field to particle positions
    if order == 1:
        Exi = firstOrderField(pos, Exj, grid)  # CIC interpolation
    else:
        Exi = zerothOrderField(pos, Exj, grid)  # NGP interpolation

    # Step 4: Particle Push
    # Update velocities: v^(n+1) = v^n + (q/m) * E * dt
    vel = vel + (q/m) * Exi * dt

    # Update positions: x^(n+1) = x^n + v^(n+1) * dt
    pos = pos + vel * dt

    # Step 5: Apply Periodic Boundary Conditions
    PeriodicBC(pos, grid)

    # Step 6: Energy Diagnostics
    # Calculate kinetic and field energy (should be conserved in ideal case)
    en = KineticEnergy(vel)
    ee = EfieldEnergy(Exj)
    KE[n] = m * en
    EE[n] = grid.dx * ee

    # Generate diagnostic plots (phase space, density, field)
    CreatePosVelPlot(pos, vel, rho, Exj, n+1,
                     grid.xlower, grid.xupper, vlower, vupper)
    clf()

####################################################################
###                      OUTPUT RESULTS                          ###
####################################################################

# Save energy history to file
DataOut = column_stack((time, KE, EE))
KEname = "Energies" + str('%04d' % N) + "_dt" + str('%2.2f' % dt) + ".txt"
savetxt(KEname, DataOut)

print("Simulation complete!")
print(f"Output saved to: {KEname}")
print(f"Final KE: {KE[-1]:.6f}, Final EE: {EE[-1]:.6f}")
print(f"Total Energy: {KE[-1] + EE[-1]:.6f}")