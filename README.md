# Computational Plasma Physics - PIC Simulations

This repository contains **Particle-in-Cell (PIC)** simulation codes for computational plasma modeling, developed for AA545 - Computational Plasma Modeling at the University of Washington (Spring 2013).

## Overview

The code implements a 1D electrostatic PIC method to solve the **Vlasov-Poisson system** for collisionless plasma dynamics. This allows studying fundamental plasma phenomena such as:
- Landau damping
- Two-stream instability
- Plasma oscillations
- Wave-particle interactions

## Repository Structure

```
CompPlasmas/
├── README.md                           # This file
├── PIC/                                # Main simulation directory
│   ├── PIC_Vlasov_Poison.py           # Main simulation driver
│   ├── auxiliary_functions.py          # Core PIC algorithms and utilities
│   ├── Part1/                          # Project Part 1 files
│   │   ├── Project_PIC_part1.pdf      # Assignment description
│   │   ├── report.pdf                  # Part 1 report
│   │   ├── report.tex                  # LaTeX source
│   │   └── ke_energyPlots.py          # Energy analysis plots
│   └── Part2/                          # Project Part 2 files
│       ├── Project_PIC_part2.pdf      # Assignment description
│       ├── report.tex                  # LaTeX source
│       ├── make_plots.py               # Post-processing and plotting
│       └── Energies*.txt               # Simulation output data
```

## File Descriptions

### Core Simulation Files

#### `PIC_Vlasov_Poison.py`
**Main simulation driver** - Orchestrates the entire PIC simulation workflow:
- Sets simulation parameters (grid size, particle count, time steps)
- Initializes particle positions and velocities
- Executes the main time-stepping loop with the PIC algorithm
- Outputs energy history and diagnostic plots

**Key sections:**
- `SIMULATION PARAMETERS`: Configure domain, particles, time integration
- `INITIALIZATION`: Set up grid and initial conditions
- `MAIN TIME-STEPPING LOOP`: Core PIC cycle (particle weighting → field solve → particle push)
- `OUTPUT RESULTS`: Save energy data and print diagnostics

#### `auxiliary_functions.py`
**Core PIC library** - Contains all fundamental algorithms and helper functions:

| Function | Purpose |
|----------|---------|
| `createGrid` | Grid class for spatial discretization |
| `EfieldSolve()` | FFT-based Poisson solver for electric field |
| `firstOrderParticle()` | Cloud-in-Cell (CIC) particle-to-grid weighting |
| `firstOrderField()` | CIC grid-to-particle field interpolation |
| `zerothOrderParticle()` | Nearest Grid Point (NGP) particle weighting |
| `zerothOrderField()` | NGP field interpolation |
| `PeriodicBC()` | Apply periodic boundary conditions |
| `KineticEnergy()` | Calculate total particle kinetic energy |
| `EfieldEnergy()` | Calculate electric field energy |
| `SinosoidalVel()` | Initialize sinusoidal velocity perturbations |
| `Initialization()` | Random particle initialization |
| `CreatePosVelPlot()` | Generate diagnostic plots |
| `VelocityHistogram()` | Plot velocity distribution |

### Post-Processing Files

#### `Part1/ke_energyPlots.py`
Creates kinetic energy history plots for convergence studies with varying particle counts and time steps.

#### `Part2/make_plots.py`
Generates analysis plots including:
- Field and kinetic energy evolution
- Dispersion relation comparison (numerical vs analytical)
- Convergence studies

## Requirements

### Python Dependencies
```bash
numpy      # Array operations
scipy      # FFT and scientific computing
matplotlib # Plotting (pylab)
```

### Installation
```bash
# Using pip
pip install numpy scipy matplotlib

# Using conda
conda install numpy scipy matplotlib
```

## How to Run

### Basic Simulation

1. **Navigate to the PIC directory:**
   ```bash
   cd PIC
   ```

2. **Run the main simulation:**
   ```bash
   python PIC_Vlasov_Poison.py
   ```

3. **Output:**
   - Energy history file: `Energies0064_dt0.31.txt`
   - Diagnostic plots: `tracking000_.png`, `tracking001_.png`, etc.

### Customizing Parameters

Edit `PIC_Vlasov_Poison.py` to modify simulation parameters:

```python
# Spatial resolution
Ngrid  = 32              # Number of grid points (try 64, 128 for higher resolution)

# Particle count
N = 64                   # Number of particles (try 128, 512, 2048 for better statistics)

# Time integration
Tend = 20.*pi            # Final time
nsteps = 200             # Number of time steps (affects dt = Tend/nsteps)

# Numerical scheme
order = 1                # 0 = NGP (zeroth-order), 1 = CIC (first-order, recommended)
```

### Initial Conditions

The code supports multiple initialization methods:

**1. Landau Damping (default):**
```python
vel = SinosoidalVel(0.005, pos, 0.0)  # Small sinusoidal perturbation
```

**2. Gaussian Velocity Distribution:**
```python
stdev = fwhm/(2.*sqrt(2.*log(2.)))
pos, vel = Initialization(N, grid, stdev)
```

**3. Two-Stream Instability:**
```python
speed = 0.1
delta = 0.001
vel1 = speed*ones(N) + SinosoidalVel(delta, pos1, 0.0)
vel2 = -speed*ones(N) + SinosoidalVel(delta, pos1, pi)
vel = concatenate((vel1, vel2))
```

## Understanding the Output

### Energy History File
The output file (e.g., `Energies0064_dt0.31.txt`) contains three columns:
```
time    kinetic_energy    field_energy
0.00    0.0078            0.0000
0.31    0.0077            0.0001
...
```

**Energy conservation check:** Total energy (KE + EE) should remain approximately constant throughout the simulation. Increasing trends indicate numerical heating.

### Diagnostic Plots
Each `tracking###_.png` file shows:
- **Top-left:** Phase space (position vs velocity) - shows particle distribution
- **Top-right:** Charge density on grid
- **Bottom-right:** Electric field on grid

## Algorithm Details

### The PIC Cycle

Each time step follows this sequence:

1. **Particle → Grid (Scatter):** Weight particle charges to grid points using shape functions
2. **Field Solve:** Solve Poisson equation ∇²φ = -ρ using FFT, compute E = -∇φ
3. **Grid → Particle (Gather):** Interpolate electric field to particle positions
4. **Particle Push:** Update velocities (v += qE/m·dt) and positions (x += v·dt)
5. **Boundary Conditions:** Apply periodic wrapping
6. **Diagnostics:** Calculate and save energy components

### Weighting Schemes

**Zeroth-Order (NGP):**
- Assigns entire particle charge to nearest grid point
- First-order accurate but noisy
- Fast but less smooth

**First-Order (CIC):**
- Distributes charge linearly to two neighboring grid points
- Second-order accurate with reduced noise
- **Recommended for most simulations**

## Performance Optimizations

Recent improvements include:

✅ **Vectorized operations** - Energy calculations ~10-100× faster
✅ **Optimized boundary conditions** - Modulo-based periodic wrapping
✅ **Efficient grid connectivity** - NumPy array initialization
✅ **Comprehensive documentation** - Detailed comments and docstrings

## Post-Processing

### Analyze Energy Evolution
```bash
cd Part1
python ke_energyPlots.py
```
Generates `KE_history.png` comparing different resolutions.

### Dispersion Relations
```bash
cd Part2
python make_plots.py
```
Creates plots analyzing:
- Energy oscillations
- Numerical dispersion vs analytical theory

## Physical Parameters

The code uses **normalized units** where:
- ω_pe (plasma frequency) = 1
- Debye length λ_D = 1
- Particle mass m = 1
- Particle charge q = 1

## Typical Convergence Studies

### Resolution Study
```python
# Test different grid resolutions
Ngrid_values = [16, 32, 64, 128]
```

### Particle Count Study
```python
# Test particle statistics convergence
N_values = [64, 128, 512, 2048, 8192]
```

### Time Step Study
```python
# Test temporal accuracy
nsteps_values = [100, 200, 400, 800]  # Smaller dt = larger nsteps
```

## Common Issues and Solutions

**Issue:** Energy is not conserved (total energy grows)
**Solution:** Reduce time step (increase `nsteps`) or use higher-order weighting (`order=1`)

**Issue:** Simulation is too slow
**Solution:** Reduce particle count `N` or grid points `Ngrid` for testing

**Issue:** Results are too noisy
**Solution:** Increase particle count or use CIC weighting (`order=1`)

## References

- Birdsall, C. K., & Langdon, A. B. (2004). *Plasma Physics via Computer Simulation*
- Hockney, R. W., & Eastwood, J. W. (1988). *Computer Simulation Using Particles*

## Author

Original code: sousae (2013)
Course: AA545 - Computational Plasma Modeling
Instructor: Prof. Uri Shumlak, University of Washington

## License

Educational use - University of Washington
