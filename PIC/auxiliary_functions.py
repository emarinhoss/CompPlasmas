# -*- coding: utf-8 -*-
"""
Auxiliary functions for Particle-in-Cell (PIC) plasma simulation

This module contains helper functions for:
- Particle initialization and boundary conditions
- Particle weighting (particle-to-grid mapping)
- Field weighting (grid-to-particle mapping)
- Energy calculations
- Field solving using FFT-based Poisson solver
- Visualization utilities

Created on Thu Apr  4 19:24:01 2013
@author: sousae
"""
from numpy import *
from random import *
from pylab import *
from scipy import sparse
from scipy import fftpack

def Initialization(N, grid, stdev):
    """
    Initialize particle positions and velocities.

    Parameters:
    -----------
    N : int
        Number of particles
    grid : createGrid object
        Grid object containing domain information
    stdev : float
        Standard deviation for Gaussian velocity distribution

    Returns:
    --------
    pos : ndarray
        Particle positions uniformly distributed in domain
    vel : ndarray
        Particle velocities from Gaussian distribution
    """
    # Vectorized initialization for better performance
    vel = array([gauss(0.0, stdev) for _ in range(N)])
    pos = uniform(grid.xlower, grid.xupper, N)

    return pos, vel
    
    
def PeriodicBC(pos, grid):
    """
    Apply periodic boundary conditions to particle positions.

    Particles leaving one side of the domain re-enter from the opposite side.
    This function modifies the position array in-place for efficiency.

    Parameters:
    -----------
    pos : ndarray
        Particle positions (modified in-place)
    grid : createGrid object
        Grid object containing domain boundaries
    """
    # Vectorized periodic boundary conditions - much faster than loops
    d = grid.xupper - grid.xlower

    # Use modulo operation for periodic wrapping
    pos[:] = grid.xlower + ((pos - grid.xlower) % d)
            
def KineticEnergy(vel):
    """
    Calculate total kinetic energy of all particles.

    Uses vectorized operations for optimal performance.
    KE = sum(0.5 * m * v^2) where m=1 for all particles

    Parameters:
    -----------
    vel : ndarray
        Particle velocities

    Returns:
    --------
    float
        Total kinetic energy
    """
    # Vectorized calculation - much faster than loop
    return 0.5 * sum(vel * vel)
    
def VelocityHistogram(vx, N, Tend):
    """
    Create and save a histogram of particle velocity distribution.

    Parameters:
    -----------
    vx : ndarray
        Particle velocities
    N : int
        Number of particles (used in filename)
    Tend : float
        Final simulation time (used in filename)
    """
    clf()
    hist(vx, bins=40)
    xlabel("Velocity")
    ylabel("Number of particles")
    histname = "histogram_N" + str('%04d' % N) + "_T" + str('%2.2f' % Tend) + ".png"
    savefig(histname, dpi=100)
    clf()
    
def CreatePosVelPlot(pos, vel, E, r, n, xl, xu, vl, vu):
    """
    Create diagnostic plots showing phase space and field quantities.

    Creates a 2x2 plot with:
    - (1,1): Phase space (position vs velocity)
    - (2,2): Charge density
    - (2,4): Electric field

    Parameters:
    -----------
    pos : ndarray
        Particle positions
    vel : ndarray
        Particle velocities
    E : ndarray
        Electric field on grid
    r : ndarray
        Charge density on grid
    n : int
        Time step number (for filename)
    xl, xu : float
        Lower and upper position limits
    vl, vu : float
        Lower and upper velocity limits
    """
    subplot(2,2,1)
    plot(pos, vel, '.b'), axis([xl,xu,vl,vu])
    xlabel("Position")
    ylabel("Velocity")
    subplot(2,2,2)
    plot(r,'-*')
    xlabel("Grid point")
    ylabel("Charge density")
    subplot(2,2,4)
    plot(E,'-o')
    xlabel("Grid point")
    ylabel("Electric field")
    figname = "tracking" +str('%03d' % n) + '_.png'
    savefig(figname, dpi=100)

def EfieldEnergy(E):
    """
    Calculate total electric field energy on the grid.

    Energy = sum(E^2) * dx / 2, where dx is handled by caller

    Parameters:
    -----------
    E : ndarray
        Electric field values on grid points

    Returns:
    --------
    float
        Total electric field energy density
    """
    # Vectorized calculation - much faster than loop
    return sum(E * E)
    
class createGrid:
    """
    Grid class for spatial discretization in PIC simulation.

    Stores grid points, spacing, and connectivity information for
    particle weighting and field interpolation.

    Attributes:
    -----------
    xlower : float
        Lower boundary of spatial domain
    xupper : float
        Upper boundary of spatial domain
    gPoints : int
        Number of grid points
    grid : ndarray
        Grid point locations
    dx : float
        Grid spacing (uniform)
    connect : ndarray
        Connectivity array for cell-to-node mapping
    """

    def __init__(self, xl, xu, npoints):
        """
        Initialize grid with uniform spacing.

        Parameters:
        -----------
        xl : float
            Lower domain boundary
        xu : float
            Upper domain boundary
        npoints : int
            Number of grid points
        """
        self.xlower = xl
        self.xupper = xu
        self.gPoints = npoints
        self.grid = linspace(xl, xu, npoints)
        self.dx = self.grid[1] - self.grid[0]

        # Create connectivity array: each cell connects to two nodes
        # Vectorized for better performance
        self.connect = zeros((npoints-1, 2), dtype=int)
        self.connect[:, 0] = arange(npoints-1)
        self.connect[:, 1] = arange(1, npoints)
        
def EfieldSolve(rho, grid):
    """
    Solve Poisson equation for electric field using FFT method.

    Solves: ∇²φ = -ρ  =>  E = -∇φ
    In Fourier space: φ(k) = ρ(k) / k²
                      E(k) = -i*k*φ(k)

    This is the spectral Poisson solver - very accurate and efficient
    for periodic domains.

    Parameters:
    -----------
    rho : ndarray
        Charge density on grid
    grid : createGrid object
        Grid object containing spatial information

    Returns:
    --------
    ndarray
        Electric field on grid points (real-valued)
    """
    ii = complex(0, 1)

    # Transform charge density to Fourier space
    rhofft = fftpack.fft(rho)

    # Get wave numbers for FFT
    kx = fftfreq(grid.gPoints, grid.dx)
    kx = 2. * pi / (grid.xupper - grid.xlower) * kx

    # Avoid division by zero at k=0 (uniform background neutralizes)
    kx[kx == 0] = 1.e-16

    # Solve for potential in Fourier space: φ(k) = -ρ(k) / k²
    phi = -rhofft / (kx * kx)

    # Electric field in Fourier space: E(k) = -i*k*φ(k)
    Efft = -ii * kx * phi

    # Transform back to real space
    E_x = fftpack.ifft(Efft)

    return E_x.real
    
def zerothOrderParticle(pos, grid):
    """
    Zeroth-order (nearest grid point) particle weighting.

    Maps particle charges to the nearest grid point (NGP scheme).
    This is first-order accurate but can be noisy.

    Parameters:
    -----------
    pos : ndarray
        Particle positions
    grid : createGrid object
        Grid object

    Returns:
    --------
    ndarray
        Charge density on grid points
    """
    N = size(pos)
    dens = zeros(grid.gPoints)

    # Map each particle to grid (scatter operation - hard to vectorize)
    for k in range(N):
        # Find cell containing particle
        el = int((pos[k] + grid.xupper) / grid.dx)

        # Assign to nearest grid point
        if pos[k] <= grid.grid[grid.connect[el, 0]] + 0.5 * grid.dx:
            dens[grid.connect[el, 0]] += 1.
        else:
            dens[grid.connect[el, 1]] += 1.

    # Apply periodic boundary condition
    dens[0] += dens[grid.gPoints-1]
    dens[grid.gPoints-1] = dens[0]

    return dens
            
def zerothOrderField(pos, Efield, grid):
    """
    Zeroth-order (nearest grid point) field weighting.

    Maps electric field from grid to particles using nearest point (NGP).
    Inverse operation of zerothOrderParticle.

    Parameters:
    -----------
    pos : ndarray
        Particle positions
    Efield : ndarray
        Electric field on grid
    grid : createGrid object
        Grid object

    Returns:
    --------
    ndarray
        Electric field at particle positions
    """
    N = size(pos)
    E_part = zeros(N)

    # Gather field values to particles
    for k in range(N):
        # Find cell containing particle
        el = int((pos[k] + grid.xupper) / grid.dx)

        # Use nearest grid point value
        if pos[k] <= grid.grid[grid.connect[el, 0]] + 0.5 * grid.dx:
            E_part[k] = Efield[grid.connect[el, 0]]
        else:
            E_part[k] = Efield[grid.connect[el, 1]]

    return E_part
            
def firstOrderParticle(pos, grid):
    """
    First-order (linear) particle weighting - Cloud-in-Cell (CIC) method.

    Maps particle charges to grid using linear interpolation.
    This is second-order accurate and reduces noise compared to NGP.

    The weight is proportional to distance from opposite node:
    w_left = (x_right - x_particle) / dx
    w_right = (x_particle - x_left) / dx

    Parameters:
    -----------
    pos : ndarray
        Particle positions
    grid : createGrid object
        Grid object

    Returns:
    --------
    ndarray
        Charge density on grid points
    """
    N = size(pos)
    dens = zeros(grid.gPoints)

    # Linear weighting to both neighboring nodes
    for k in range(N):
        # Find cell containing particle
        el = int((pos[k] + grid.xupper) / grid.dx)

        # Distribute charge based on distance (linear interpolation)
        dens[grid.connect[el, 0]] += abs(grid.grid[grid.connect[el, 1]] - pos[k]) / grid.dx
        dens[grid.connect[el, 1]] += abs(pos[k] - grid.grid[grid.connect[el, 0]]) / grid.dx

    return dens
        
def firstOrderField(pos, Efield, grid):
    """
    First-order (linear) field weighting.

    Maps electric field from grid to particles using linear interpolation.
    This is the inverse operation of firstOrderParticle, ensuring
    consistency between particle and field weighting.

    Parameters:
    -----------
    pos : ndarray
        Particle positions
    Efield : ndarray
        Electric field on grid
    grid : createGrid object
        Grid object

    Returns:
    --------
    ndarray
        Electric field at particle positions
    """
    N = size(pos)
    E_part = zeros(N)

    # Linear interpolation from grid to particles
    for k in range(N):
        # Find cell containing particle
        el = int((pos[k] + grid.xupper) / grid.dx)

        # Interpolate field value using linear weights
        E_part[k] = ((grid.grid[grid.connect[el, 1]] - pos[k]) / grid.dx *
                     Efield[grid.connect[el, 0]] +
                     (pos[k] - grid.grid[grid.connect[el, 0]]) / grid.dx *
                     Efield[grid.connect[el, 1]])

    return E_part

def SinosoidalVel(Amp, pos, phase):
    """
    Initialize sinusoidal velocity perturbation.

    Creates a velocity field: v(x) = Amp * sin(x + phase)
    Used to excite plasma waves for Landau damping studies.

    Parameters:
    -----------
    Amp : float
        Amplitude of velocity perturbation
    pos : ndarray
        Particle positions
    phase : float
        Phase shift

    Returns:
    --------
    ndarray
        Velocity values at particle positions
    """
    # Vectorized calculation - much faster than loop
    return Amp * sin(pos + phase)