# Import the libraries required for the simulation
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# ------------------------------------------------------------
# Define the physical constants
# ------------------------------------------------------------

# Universal gravitational constant (m^3 kg^-1 s^-2)
G = 6.67430e-11

# Mass of Earth in kilograms
M = 5.972e24

# Mean radius of Earth in metres
R_earth = 6371e3

# Standard gravitational parameter of Earth
mu = G * M

# ------------------------------------------------------------
# Define the initial conditions
# ------------------------------------------------------------

# Initial satellite altitude of 400 km, converted into metres
altitude = 400e3

# Calculate the distance from the centre of Earth
r0 = R_earth + altitude

# Calculate the velocity required for a circular orbit
v_circular = np.sqrt(mu / r0)

# Initial satellite position
x0 = r0
y0 = 0

# Initial velocity is perpendicular to the position vector
vx0 = 0
vy0 = v_circular

# Store the initial positions and velocities in a list
initial_conditions = [x0, y0, vx0, vy0]

# ------------------------------------------------------------
# Define the equations of motion
# ------------------------------------------------------------

# This function calculates the rate of change of each variable
# at a given time and satellite position
def orbital_motion(t, state):

    # Extract the position and velocity components
    x, y, vx, vy = state

    # Calculate the distance from the centre of Earth
    r = np.sqrt(x**2 + y**2)

    # Calculate gravitational acceleration in each direction
    ax = -mu * x / r**3
    ay = -mu * y / r**3

    # Return the derivatives of position and velocity
    return [vx, vy, ax, ay]

# ------------------------------------------------------------
# Calculate the theoretical orbital period
# ------------------------------------------------------------

# Kepler's third law gives the time for one circular orbit
period = 2 * np.pi * np.sqrt(r0**3 / mu)

# Simulate three complete orbital periods
t_start = 0
t_end = 3 * period

# Generate 3000 equally spaced times for plotting the results
time = np.linspace(t_start, t_end, 3000)

# ------------------------------------------------------------
# Numerically solve the equations of motion
# ------------------------------------------------------------

# solve_ivp solves a system of initial-value differential equations
# RK45 uses an adaptive Runge-Kutta integration method
# rtol and atol control the numerical error tolerances
solution = solve_ivp(
    orbital_motion,
    (t_start, t_end),
    initial_conditions,
    t_eval=time,
    method="RK45",
    rtol=1e-9,
    atol=1e-9
)

# Check whether the numerical solver completed successfully
if not solution.success:
    raise RuntimeError(solution.message)

# Extract the calculated positions and velocities
x, y, vx, vy = solution.y

# ------------------------------------------------------------
# Calculate additional orbital properties
# ------------------------------------------------------------

# Calculate the satellite's distance from Earth's centre
radius = np.sqrt(x**2 + y**2)

# Calculate the satellite's altitude above Earth's surface
height = radius - R_earth

# Calculate the magnitude of the satellite's velocity
speed = np.sqrt(vx**2 + vy**2)

# ------------------------------------------------------------
# Display the calculated results to three significant figures
# ------------------------------------------------------------

print("SATELLITE ORBITAL SIMULATION")
print("-" * 40)

print(f"Initial altitude: {altitude / 1000:.3g} km")
print(f"Circular velocity: {v_circular / 1000:.3g} km/s")
print(f"Orbital period: {period / 60:.3g} minutes")
print(f"Minimum altitude: {np.min(height) / 1000:.3g} km")
print(f"Maximum altitude: {np.max(height) / 1000:.3g} km")
print(f"Mean velocity: {np.mean(speed) / 1000:.3g} km/s")

# ------------------------------------------------------------
# Plot the satellite trajectory
# ------------------------------------------------------------

# Create a figure and its plotting axes
fig, ax = plt.subplots(figsize=(8, 8))

# Create a circular representation of Earth
earth = plt.Circle(
    (0, 0),
    R_earth / 1000,
    color="royalblue",
    alpha=0.8,
    label="Earth"
)

# Add Earth to the graph
ax.add_patch(earth)

# Plot the satellite trajectory, converting metres into kilometres
ax.plot(
    x / 1000,
    y / 1000,
    color="darkorange",
    linewidth=2,
    label="Satellite trajectory"
)

# Mark the satellite's initial position
ax.scatter(
    x0 / 1000,
    y0 / 1000,
    color="red",
    label="Initial position",
    zorder=5
)

# Ensure equal scaling on both axes to prevent distortion
ax.set_aspect("equal")

# Add axis labels, title, grid and legend
ax.set_xlabel("x position (km)")
ax.set_ylabel("y position (km)")
ax.set_title("Circular Satellite Orbit Around Earth")
ax.grid(alpha=0.3)
ax.legend()

# Adjust the layout to prevent labels from being cut off
plt.tight_layout()

# Save the graph as a high-resolution image
plt.savefig("circular_orbit.png", dpi=300, bbox_inches="tight")

# Display the graph
plt.show()
