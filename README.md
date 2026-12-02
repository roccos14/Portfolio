# Astrophysics and Aerospace Portfolio

## About Me

I am a second-year BSc Astrophysics student at Royal Holloway,
University of London, expecting to graduate in 2028.

My main interests are spacecraft technology, orbital mechanics,
satellite systems and aerospace engineering.

This portfolio documents projects undertaken outside my university
coursework to explore how physics, mathematics and programming
can be applied to the aerospace and space industries.

I am currently seeking a summer 2027 internship where I can
develop my technical skills and gain practical industry experience.

## Completed Projects

### 01 - Satellite Orbital Mechanics Simulator

**Completed:** December 2026  
**Language:** Python  
**Libraries:** NumPy, SciPy, Matplotlib and Pillow

[View the full project](01-Satellite-Orbital-Mechanics/)

This project investigates satellite orbital dynamics around Earth
using Newtonian mechanics and numerical integration.

The aim was to explore how initial altitude and velocity affect
satellite trajectories, whilst investigating the accuracy and
computational efficiency of different numerical methods.

#### Investigations

- Circular and elliptical satellite orbits.
- Relationship between altitude, orbital velocity and period.
- Parabolic and hyperbolic escape trajectories.
- Detection of trajectories that intersect Earth's surface.
- Numerical and analytical eccentricity calculations.
- Conservation of energy and angular momentum.
- Comparison of RK23, RK45 and DOP853 integration methods.
- Numerical error analysis.
- Animated satellite trajectories.

#### Orbital Trajectories

![Orbital trajectories](01-Satellite-Orbital-Mechanics/results/trajectory_comparison.png)

#### Key Findings

- Increasing orbital altitude decreases circular orbital velocity
  and increases orbital period.
- Satellites require approximately 1.414 times their circular
  orbital velocity to reach the theoretical escape threshold.
- Numerical orbital periods closely agree with analytical
  predictions from Kepler's third law.
- Energy and angular momentum are approximately conserved
  throughout the tested bound trajectories.
- DOP853 required approximately 96% fewer function evaluations
  than RK23 at a relative tolerance of 1e-9, whilst achieving
  a smaller orbital period error in the tested simulation.

#### Numerical Solver Comparison

![Solver comparison](01-Satellite-Orbital-Mechanics/results/solver_comparison.png)

The full project contains mathematical derivations, commented
Python code, numerical results, graphs, an orbital animation
and a discussion of the limitations of the model.

[Full investigation and results](01-Satellite-Orbital-Mechanics/README.md)

## Technical Skills

| Area | Skills |
|---|---|
| Programming | Python, NumPy, SciPy, Matplotlib |
| Computational physics | Numerical integration, differential equations, physical simulations |
| Mathematical modelling | Calculus, linear algebra, Fourier analysis |
| Data analysis | Scientific visualisation, numerical validation, error analysis |
| Scientific communication | Technical documentation, mathematical derivations |

## Education

**Royal Holloway, University of London**

BSc (Hons) Astrophysics | 2025–2028 (Expected)

**First-year result: 69% (2:1)**

Relevant areas of study:

- Scientific computing
- Mathematical methods
- Classical mechanics
- Electromagnetism
- Quantum mechanics
- Optics
- Astrophysics

## Future Projects

### Heat Shield Thermal Protection Modelling
Investigation of heat transfer through thermal protection
materials using numerical solutions to the heat equation.

### Spacecraft Atmospheric Re-entry Simulation
Numerical modelling of atmospheric drag, spacecraft
deceleration and aerodynamic heating during re-entry.

These projects will build on my understanding of computational
physics, thermodynamics and numerical modelling alongside
my Astrophysics degree.

## Career Interests

- Spacecraft engineering
- Satellite technology
- Aerospace engineering
- Rocket propulsion
- Computational astrophysics
- Space exploration

## Development Approach

The projects in this portfolio explore applications of the
scientific and computational methods studied during my degree.

AI-assisted tools have been used to support code development,
debugging, numerical testing and documentation. Further details
are included within the individual project documentation.

## Contact

Open to summer 2027 internship opportunities within the
aerospace and space industries.

Email: [roccostratford14@gmail.com](https://github.com/roccos14)
