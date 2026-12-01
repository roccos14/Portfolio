# Satellite Orbital Mechanics Simulator

**Author:** Rocco Stratford  
**Degree:** BSc Astrophysics, Royal Holloway, University of London  
**Project started:** December 2026

## Introduction

This project investigates the orbital motion of satellites around Earth using Newtonian mechanics and numerical modelling in Python. It explores how initial altitude and velocity affect a satellite's trajectory, and how accurately different numerical integration methods reproduce the expected motion.

The project connects the mathematical and computational methods studied during my Astrophysics degree with applications in satellite technology and spacecraft engineering.

## Research question

How do the initial altitude and tangential velocity of a satellite affect its orbital trajectory, period and whether it remains in orbit? How accurately can these trajectories be modelled numerically?

## Objectives

- Simulate circular, elliptical, parabolic and hyperbolic trajectories.
- Investigate the relationship between altitude, orbital speed and period.
- Identify trajectories that intersect the Earth's surface.
- Compare numerical orbital periods and eccentricities with analytical predictions.
- Investigate conservation of energy and angular momentum.
- Compare the accuracy and computational cost of three numerical integration methods.
- Visualise satellite motion using plots and an animation.

## Mathematical theory

### Equations of motion

Newton's law of gravitation gives the magnitude of the attractive force between Earth and a satellite:

$$F = \frac{GMm}{r^2}$$

where $G$ is the gravitational constant, $M$ is Earth's mass, $m$ is the satellite mass and $r$ is the distance from Earth's centre. Defining $\mu=GM$, Newton's second law gives the vector acceleration

$$\mathbf{a}=-\frac{\mu}{r^3}\mathbf{r}.$$

In two dimensions, $r=\sqrt{x^2+y^2}$, so the equations solved by the program are

$$\frac{dx}{dt}=v_x,\qquad \frac{dy}{dt}=v_y,$$

$$\frac{dv_x}{dt}=-\frac{\mu x}{(x^2+y^2)^{3/2}},\qquad \frac{dv_y}{dt}=-\frac{\mu y}{(x^2+y^2)^{3/2}}.$$

The initial position is $(R_E+H,0)$, where $H$ is altitude and $R_E$ is Earth's mean radius. The initial velocity is tangential, with $v_x=0$ and $v_y=v_0$.

### Circular and escape velocities

For a circular orbit, equating the gravitational and centripetal accelerations gives

$$\frac{v_c^2}{r}=\frac{\mu}{r^2},\qquad v_c=\sqrt{\frac{\mu}{r}}.$$

The escape speed is found by setting the specific mechanical energy equal to zero:

$$v_{esc}=\sqrt{\frac{2\mu}{r}}=\sqrt{2}v_c.$$

### Orbital period and eccentricity

For a bound elliptical orbit with semi-major axis $a$, Kepler's third law gives

$$T=2\pi\sqrt{\frac{a^3}{\mu}}.$$

For a circular orbit, $a=r$. For a tangential start at speed $v_0=fv_c$, the theoretical eccentricity is

$$e=|f^2-1|.$$

A circle has $e=0$, an ellipse has $0<e<1$, a parabola has $e=1$, and a hyperbola has $e>1$. An ellipse may intersect Earth if its periapsis lies below the surface; in that case the simulation stops at impact.

The numerical eccentricity is independently calculated from the simulated positions and velocities using the eccentricity vector:

$$\mathbf{e}=\frac{\mathbf{v}\times\mathbf{h}}{\mu}-\frac{\mathbf{r}}{r},\qquad e=|\mathbf{e}|.$$

### Conservation laws

Specific mechanical energy (energy per unit mass) and specific angular momentum in the orbital plane are

$$\varepsilon=\frac{v^2}{2}-\frac{\mu}{r},\qquad h=xv_y-yv_x.$$

Both are constant in the ideal Newtonian two-body model. For bound orbits, numerical drift is measured using $|\varepsilon(t)-\varepsilon(0)|/|\varepsilon(0)|$ and $|h(t)-h(0)|/|h(0)|$.

## Computational method

The program uses NumPy for calculations, SciPy's `solve_ivp` for numerical integration, and Matplotlib for visualisation. All internal calculations use SI units. Graphs and tables convert distances to kilometres and periods to minutes where appropriate.

The Earth constants are $G=6.67430\times10^{-11}$ m³ kg⁻¹ s⁻², $M=5.972\times10^{24}$ kg and $R_E=6371$ km. Earth is fixed at the origin and the satellite is treated as a test particle.

The main simulations use RK45 with relative tolerance `rtol=1e-9` and absolute tolerance `atol=1e-11`. The integrator selects its own internal time steps; 3,000 equally spaced output samples are produced from its dense solution for analysis and plotting.

The numerical orbital period is obtained from successive upward crossings of the positive horizontal axis (the starting crossing at time zero is excluded). The simulated period is therefore measured from the trajectory, rather than simply reusing Kepler's theoretical formula. The solver also detects inward crossings of Earth's surface and terminates the integration there.

For the solver comparison, RK23, RK45 and DOP853 are run over the same ten theoretical orbital periods at relative tolerances of 1e-5, 1e-7 and 1e-9. Absolute tolerance is set to one hundredth of the relative tolerance. The number of right-hand-side function evaluations is used as a simple proxy for computational cost, rather than measuring execution time.

## Results

The following results were obtained from a test run of the supplied script. Results in the README and exported CSV files are displayed to two decimal places. Small nonzero values and solver tolerances use scientific notation with two decimal places in the coefficient; whole-number counts remain integers. All calculations and graphs use unrounded numerical values. In the CSV files, `nan` (NaN, meaning Not a Number) denotes an unavailable or physically inapplicable value, not zero. Small differences between software versions are expected.

### 1. Circular orbit at 400 km

| Quantity | Result |
|---|---:|
| Initial altitude | 400 km |
| Initial orbital radius | 6,771 km |
| Theoretical circular speed | 7.67 km/s |
| Numerical mean speed | 7.67 km/s |
| Theoretical period | 92.42 min |
| Numerical period | 92.42 min |
| Relative period error | 1.75e-9 |
| Maximum sampled radial deviation (three periods) | 0.04 m |

![Circular orbit at 400 km](results/circular_orbit.png)

The satellite follows an approximately circular path when its initial tangential velocity is set to the theoretical circular velocity. The displayed periods agree to two decimal places; the relative period error is calculated before rounding. The small radial deviation is a measure of numerical error in this idealised model, not a prediction of real-world satellite positioning accuracy.

### 2. Effect of altitude

Eight circular trajectories were simulated, each over three theoretical periods.

| Altitude (km) | Numerical mean speed (km/s) | Theoretical period (min) | Numerical period (min) |
|---:|---:|---:|---:|
| 200 | 7.79 | 88.35 | 88.35 |
| 400 | 7.67 | 92.42 | 92.42 |
| 800 | 7.46 | 100.72 | 100.72 |
| 2,000 | 6.90 | 127.04 | 127.04 |
| 5,000 | 5.92 | 201.12 | 201.12 |
| 10,000 | 4.93 | 347.44 | 347.44 |
| 20,000 | 3.89 | 710.32 | 710.32 |
| 35,786 | 3.07 | 1,435.72 | 1,435.72 |

![Altitude versus orbital speed and period](results/altitude_comparison.png)

The numerical results follow the expected relationships: circular speed decreases as $r^{-1/2}$, while period increases as $r^{3/2}$. The relative period errors are approximately 1.75e-9 across the tested altitudes. Note that the 200 km orbit is only an idealised example: atmospheric drag matters at that altitude in reality.

Full data: [altitude_results.csv](results/altitude_results.csv).

### 3. Elliptical orbits, escape and Earth impact

Initial altitude is fixed at 400 km while the tangential velocity is varied as a fraction of circular velocity.

| Speed multiplier | Initial speed (km/s) | Theoretical eccentricity | Outcome |
|---:|---:|---:|---|
| 0.95 | 7.29 | 0.10 | Earth impact |
| 1.00 | 7.67 | 0.00 | Circular orbit |
| 1.15 | 8.82 | 0.32 | Elliptical orbit |
| $\sqrt{2}$ (1.41 rounded) | 10.85 | 1.00 | Parabolic escape |
| 1.50 | 11.51 | 1.25 | Hyperbolic escape |

![Comparison of orbital trajectories](results/trajectory_comparison.png)

For the 0.95 case, the ideal mathematical ellipse would have a periapsis approximately 803.05 km below Earth's surface. The integration stops at the surface after 16.90 minutes, rather than continuing through Earth.

At 1.15 times circular speed, the satellite has a numerical period of 165.72 minutes (theoretical period 165.72 minutes). Its maximum sampled altitude is approximately 6,846.19 km, and the numerical mean eccentricity is 0.32 (rounded). The orbit is bound because its initial speed is below escape speed.

The code uses the exact square root of two as the escape-speed multiplier, not the rounded value 1.41. At the theoretical escape speed, the model produces a parabolic path. At 1.50 times circular speed, the trajectory is hyperbolic. After the same finite observation time of 277.25 minutes, the two trajectories have reached approximately 66,645.34 km and 88,004.64 km altitude, respectively. They are classified as unbound from their initial energy and eccentricity, not merely because they leave the plotting region. No finite orbital period exists for these cases.

The maximum absolute numerical eccentricity error across the five cases was below 4.00e-9 in this run. The numerical circular eccentricity is close to zero, rather than exactly zero, due to discretisation and floating-point effects.

#### Why some orbital periods are recorded as NaN

| Trajectory | Theoretical period (min) | Numerical period (min) |
|---|---:|---:|
| Earth impact | N/A | N/A |
| Circular orbit | 92.42 | 92.42 |
| Elliptical orbit | 165.72 | 165.72 |
| Parabolic escape | N/A | N/A |
| Hyperbolic escape | N/A | N/A |

In `trajectory_results.csv`, the unavailable periods shown as N/A above are exported as `nan` (NaN, or Not a Number). For the Earth-impact case, the simulation stops at the surface before completing an orbit. Although a formal Keplerian period could be calculated for the ideal mathematical ellipse, the program deliberately does not report it for a trajectory that intersects Earth. Parabolic and hyperbolic escape trajectories are unbound and have no finite orbital period. These missing periods are intentional and do not indicate a numerical integration failure. They must not be interpreted as zero.

Full data: [trajectory_results.csv](results/trajectory_results.csv).

### 4. Conservation of energy and angular momentum

| Orbit | Maximum relative energy drift | Maximum relative angular momentum drift |
|---|---:|---:|
| Circular (three periods) | 5.25e-9 | 2.63e-9 |
| Elliptical (two periods) | 4.91e-9 | 2.23e-9 |

![Conservation of orbital invariants](results/conservation.png)

The small nonzero drift arises from numerical integration and interpolation errors. Both quantities are approximately conserved over the simulated intervals, consistent with the ideal model. These values are the largest deviations measured at the sampled output times, not rigorous bounds on error at every instant.

Full data: [conservation_results.csv](results/conservation_results.csv).

### 5. Comparing numerical integration methods

RK23 is a lower-order adaptive Runge–Kutta method, RK45 is an adaptive Runge–Kutta 5(4) method, and DOP853 is an eighth-order explicit Runge–Kutta method. Each was tested on the 400 km circular orbit for ten theoretical periods.

| Method | Relative tolerance | Function evaluations | Relative period error | Maximum relative energy drift |
|---|---:|---:|---:|---:|
| RK23 | 1e-5 | 4,265 | 1.80e-4 | 2.67e-4 |
| RK23 | 1e-7 | 18,143 | 1.76e-6 | 2.60e-6 |
| RK23 | 1e-9 | 83,357 | 1.74e-8 | 2.58e-8 |
| RK45 | 1e-5 | 1,322 | 7.05e-4 | 8.61e-4 |
| RK45 | 1e-7 | 3,212 | 1.63e-7 | 5.88e-7 |
| RK45 | 1e-9 | 7,706 | 1.09e-8 | 1.75e-8 |
| DOP853 | 1e-5 | 1,082 | 8.08e-6 | 2.69e-5 |
| DOP853 | 1e-7 | 1,862 | 2.58e-8 | 2.03e-7 |
| DOP853 | 1e-9 | 3,242 | 4.80e-11 | 1.96e-9 |

![Solver accuracy and computational cost](results/solver_comparison.png)

Tighter tolerances reduce the observed numerical errors but require additional function evaluations. At the tightest tolerance, DOP853 gives the smallest period error and energy drift of the three tested methods while requiring fewer function evaluations. RK45 is a reasonable default, but DOP853 performs particularly well on this smooth, non-stiff two-body problem. The results do not establish that DOP853 is universally superior, and function evaluations are not identical to measured runtime.

Full data: [solver_comparison.csv](results/solver_comparison.csv).

### 6. Orbital animation

The GIF shows one elliptical orbit using equally spaced simulated times. The satellite travels more quickly near periapsis and more slowly near apoapsis, consistent with conservation of angular momentum.

![Animated elliptical orbit](results/elliptical_orbit.gif)

The playback is accelerated for visualisation; it is not real-time.

## Limitations and further work

The model assumes a spherical Earth fixed at the origin, a satellite of negligible mass and Newtonian gravity. It neglects atmospheric drag, Earth's non-spherical gravity field, the Moon and Sun, solar radiation pressure, spacecraft manoeuvres and relativistic effects. The conclusions apply to the idealised model rather than an operational satellite mission.

The simulation covers finite time intervals. Small numerical drift can accumulate over longer integrations, and the adaptive Runge–Kutta methods used here are not symplectic. Future extensions could include a velocity-Verlet integrator, longer-term comparisons, a drag model for low Earth orbit, three-dimensional motion and orbital transfers.

## Conclusion

The simulations reproduce the expected behaviour of circular and elliptical orbits, identify surface-impact and escape trajectories, and agree closely with theoretical predictions in the tested idealised cases. Increasing orbital altitude reduces the required circular speed and increases the orbital period. Changing tangential velocity changes orbital eccentricity and determines whether the satellite remains in a bound orbit, impacts Earth or escapes.

The numerical validation shows that energy and angular momentum are approximately conserved and that the chosen solver and tolerance affect both accuracy and computational effort. This is an important consideration when modelling spacecraft motion.

## How to run

The source code is [orbital_simulation.py](orbital_simulation.py); the dependencies are in [requirements.txt](requirements.txt).

Clone or download the project, open a terminal in the project folder, and install the dependencies:

```bash
python -m pip install -r requirements.txt
python orbital_simulation.py
```

Alternatively, upload `orbital_simulation.py` to Google Colab and run it with `%run orbital_simulation.py`. Install Pillow if needed for the animation.

The script creates a `results/` folder containing all five PNG graphs, four CSV tables and the GIF animation. Re-running the script replaces those generated outputs, including the two-decimal-place CSV tables. The `results/` folder is created next to the Python file.

Tested with Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and Pillow 12.3.0. The requirements file allows compatible installed versions rather than pinning these exact versions.

## References and development acknowledgements

- Newtonian mechanics and Kepler's laws as studied in undergraduate physics.
- [SciPy solve_ivp documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html)
- [NumPy documentation](https://numpy.org/doc/)
- [Matplotlib animation documentation](https://matplotlib.org/stable/api/animation_api.html)

ChatGPT assisted with the initial and extended code, numerical testing, interpretation and README drafting. This version is an AI-assisted project implementation; the author should independently reproduce, review and understand the code and results before presenting it as personal work.
