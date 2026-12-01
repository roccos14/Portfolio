"""Idealised Earth-satellite orbital dynamics and numerical validation.
Run: python orbital_simulation.py
All distances and times inside the solver use SI units.
"""
from pathlib import Path
from numbers import Real, Integral
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from scipy.integrate import solve_ivp

# Physical constants used in the original circular-orbit model (SI units).
G = 6.67430e-11
M = 5.972e24
R_EARTH = 6371e3
MU = G * M
BASE_ALTITUDE = 400e3
# Save outputs beside the script so README links work from any working directory.
OUT = Path(__file__).resolve().parent / 'results' if '__file__' in globals() else Path('results')

# ------------------------------------------------------------
# 1. Physics and numerical solver
# ------------------------------------------------------------
def orbital_motion(t, state):
    """Return the four first-order derivatives [vx, vy, ax, ay]."""
    x, y, vx, vy = state
    # hypot calculates sqrt(x**2 + y**2), the distance to Earth's centre.
    r = np.hypot(x, y)
    # Newtonian gravity points towards the origin, hence the minus signs.
    return [vx, vy, -MU*x/r**3, -MU*y/r**3]


def earth_impact(t, state):
    """Return zero when the satellite reaches Earth's surface."""
    return np.hypot(state[0], state[1]) - R_EARTH

# Stop integration when the satellite crosses the surface inwards.
earth_impact.terminal = True
earth_impact.direction = -1


def upward_crossing(t, state):
    """Return y; an upward crossing of y=0 marks a completed orbit."""
    return state[1]

# Only count crossings with increasing y, not the halfway crossing.
upward_crossing.direction = 1
upward_crossing.terminal = False


def theoretical_orbit(altitude, speed_factor=1.0):
    """Calculate analytical two-body quantities for tangential launch."""
    r0 = R_EARTH + altitude
    vc = np.sqrt(MU/r0)
    v0 = speed_factor * vc
    # Specific means per unit satellite mass; mass cancels from the model.
    energy = 0.5*v0**2 - MU/r0
    h = r0*v0
    # For a purely tangential start, eccentricity simplifies to this form.
    e = abs(speed_factor**2 - 1)
    p = h**2/MU
    periapsis = p/(1+e)
    # Treat the exact escape speed as parabolic despite round-off error.
    bound = speed_factor < np.sqrt(2) and not np.isclose(speed_factor, np.sqrt(2), rtol=0, atol=1e-12)
    a = -MU/(2*energy) if bound else np.nan
    period = 2*np.pi*np.sqrt(a**3/MU) if bound else np.nan
    return dict(r0=r0, vc=vc, v0=v0, escape=np.sqrt(2)*vc,
                energy=energy, h=h, e=e, periapsis=periapsis,
                a=a, period=period, bound=bound)


def simulate(altitude, speed_factor=1.0, method='RK45', rtol=1e-9,
             orbits=3, duration=None, samples=3000):
    """Integrate a trajectory and calculate numerical diagnostics."""
    th = theoretical_orbit(altitude, speed_factor)
    initial = [th['r0'], 0.0, 0.0, th['v0']]
    # Use a finite observation window for unbound and impacting paths.
    circular_period = 2*np.pi*np.sqrt(th['r0']**3/MU)
    if duration is None:
        duration = orbits*th['period'] if th['bound'] else 3*circular_period
    # dense_output gives an interpolant so the returned points include
    # the actual impact time even if it lies between plotting samples.
    # rtol sets relative tolerance; atol sets an absolute error floor.
    sol = solve_ivp(orbital_motion, (0, duration), initial,
                    method=method, rtol=rtol, atol=rtol*1e-2,
                    events=(earth_impact, upward_crossing), dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    t = np.linspace(0, sol.t[-1], samples)
    x, y, vx, vy = sol.sol(t)
    r = np.hypot(x, y)
    speed = np.hypot(vx, vy)
    energy = 0.5*speed**2 - MU/r
    h = x*vy - y*vx
    # The eccentricity vector is (v cross h)/MU - r_vector/r.
    # In the orbital plane v cross h = (vy*h, -vx*h).
    e_numeric = np.hypot(vy*h/MU - x/r, -vx*h/MU - y/r)
    h_error = np.abs(h-h[0])/abs(h[0])
    # Remove the t=0 crossing. Event interpolation finds crossings between
    # integration steps, independently of the plotting sample times.
    crossings = sol.t_events[1][sol.t_events[1] > 1e-6]
    measured = float(np.mean(np.diff(np.r_[0., crossings]))) if len(crossings) else np.nan
    impact = bool(len(sol.t_events[0]))
    period_error = abs(measured-th['period'])/th['period'] if th['bound'] and not impact and np.isfinite(measured) else np.nan
    return dict(t=t, x=x, y=y, r=r, speed=speed, energy=energy, h=h,
                e_numeric=e_numeric, h_error=h_error, th=th,
                impact=impact, measured=measured, period_error=period_error,
                nfev=sol.nfev, steps=len(sol.t)-1,
                crossings=len(crossings),
                energy_rel=np.max(np.abs(energy-energy[0]))/abs(energy[0])
                if abs(energy[0]) > 1e-12*MU/th['r0'] else np.nan)

# ------------------------------------------------------------
# 2. Output helpers
# ------------------------------------------------------------
def save_figure(fig, filename):
    """Save a publication-quality PNG, show it, then release memory."""
    fig.tight_layout()
    fig.savefig(OUT/filename, dpi=180, bbox_inches='tight')
    # Colab displays plots inline; a headless Agg run only saves them.
    if plt.get_backend().lower() != 'agg':
        plt.show()
    plt.close(fig)


def format_result(value):
    """Display results to 2 d.p.; keep very small nonzero values visible."""
    # Boolean flags and text labels should not be converted to numbers.
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        return value
    # Keep whole-number counts as integers.
    if isinstance(value, Integral):
        return str(value)
    # Missing periods (impact or escape) are not zero.
    if not np.isfinite(value):
        return str(value)
    # Scientific notation keeps tiny errors and solver tolerances readable.
    if 0 < abs(value) < 0.01:
        return f"{value:.2e}"
    return f"{value:.2f}"


def write_csv(filename, rows):
    """Save dictionaries as a CSV table with column names in the header."""
    with (OUT/filename).open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows({key: format_result(value) for key, value in row.items()}
                         for row in rows)


def orbit_axes(ax):
    """Draw Earth and set equal spatial scales so orbits are not distorted."""
    ax.add_patch(plt.Circle((0, 0), R_EARTH/1000, color='royalblue', alpha=.65, label='Earth'))
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('x position (km)')
    ax.set_ylabel('y position (km)')
    ax.grid(alpha=.25)

# ------------------------------------------------------------
# 3. Investigation: circular orbit and variation with altitude
# ------------------------------------------------------------
def altitude_investigation():
    """Compare numerical circular periods and mean speeds with theory."""
    heights = np.array([200, 400, 800, 2000, 5000, 10000, 20000, 35786])
    rows = []
    circular = None
    for altitude_km in heights:
        s = simulate(altitude_km*1000)
        th = s['th']
        rows.append(dict(altitude_km=int(altitude_km),
                         theory_speed_km_s=th['vc']/1000,
                         numerical_mean_speed_km_s=np.mean(s['speed'])/1000,
                         theory_period_min=th['period']/60,
                         numerical_period_min=s['measured']/60,
                         period_relative_error=s['period_error'],
                         max_radius_error_m=np.max(np.abs(s['r']-th['r0']))))
        if altitude_km == 400:
            circular = s
    write_csv('altitude_results.csv', rows)
    print('\nALTITUDE INVESTIGATION (2 decimal places)')
    print(f"{'Altitude (km)':>14} {'Speed (km/s)':>14} {'Theory T (min)':>16} {'Numerical T':>14} {'Rel. T error':>14}")
    for row in rows:
        print(f"{row['altitude_km']:14d} {row['numerical_mean_speed_km_s']:14.2f} {row['theory_period_min']:16.2f} {row['numerical_period_min']:14.2f} {row['period_relative_error']:14.2e}")
    fig, ax = plt.subplots(figsize=(7, 7))
    orbit_axes(ax)
    ax.plot(circular['x']/1000, circular['y']/1000, color='darkorange', label='Numerical orbit')
    ax.scatter(circular['x'][0]/1000, 0, color='black', s=22, label='Start', zorder=5)
    ax.set_title('Circular orbit at 400 km altitude')
    ax.legend(loc='upper right')
    save_figure(fig, 'circular_orbit.png')
    # Plot smooth theory curves plus independently integrated values.
    grid = np.linspace(heights.min(), heights.max(), 400)
    radii = R_EARTH + grid*1000
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].plot(grid, np.sqrt(MU/radii)/1000, label='Theory')
    axes[0].scatter(heights, [r['numerical_mean_speed_km_s'] for r in rows], marker='x', label='Numerical')
    axes[0].set_ylabel('Orbital speed (km/s)')
    axes[1].plot(grid, 2*np.pi*np.sqrt(radii**3/MU)/60, label='Theory')
    axes[1].scatter(heights, [r['numerical_period_min'] for r in rows], marker='x', label='Numerical')
    axes[1].set_ylabel('Orbital period (min)')
    for ax in axes:
        ax.set_xlabel('Altitude (km)')
        ax.grid(alpha=.3)
        ax.legend()
    fig.suptitle('Effect of altitude on circular orbital motion')
    save_figure(fig, 'altitude_comparison.png')
    return circular

# ------------------------------------------------------------
# 4. Investigation: orbital shape, escape and surface impact
# ------------------------------------------------------------
def trajectory_investigation():
    """Vary initial tangential speed at the same starting altitude."""
    # sqrt(2) is the exact theoretical escape-speed multiplier.
    cases = [('Sub-circular / impact', .95), ('Circular', 1.0),
             ('Elliptical', 1.15), ('Parabolic escape', np.sqrt(2)),
             ('Hyperbolic escape', 1.50)]
    solutions, rows = {}, []
    for name, factor in cases:
        s = simulate(BASE_ALTITUDE, factor, orbits=2)
        th = s['th']
        solutions[name] = s
        rows.append(dict(case=name, velocity_factor=factor,
                         initial_speed_km_s=th['v0']/1000,
                         theoretical_eccentricity=th['e'],
                         numerical_mean_eccentricity=np.mean(s['e_numeric']),
                         max_absolute_eccentricity_error=np.max(np.abs(s['e_numeric']-th['e'])),
                         max_sampled_altitude_km=(np.max(s['r'])-R_EARTH)/1000,
                         theoretical_periapsis_altitude_km=(th['periapsis']-R_EARTH)/1000,
                         theoretical_period_min=th['period']/60 if not s['impact'] else np.nan,
                         numerical_period_min=s['measured']/60 if not s['impact'] else np.nan,
                         final_time_min=s['t'][-1]/60,
                         final_altitude_km=(s['r'][-1]-R_EARTH)/1000,
                         impact=s['impact']))
    write_csv('trajectory_results.csv', rows)
    print('\nTRAJECTORY INVESTIGATION')
    for row in rows:
        print(f"{row['case']}: v={row['initial_speed_km_s']:.2f} km/s, e={row['theoretical_eccentricity']:.2f}, impact={row['impact']}")
    # Separate panels prevent the long escape paths from hiding low orbits.
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    for ax, (name, s) in zip(axes.flat, solutions.items()):
        orbit_axes(ax)
        ax.plot(s['x']/1000, s['y']/1000, color='darkorange')
        ax.scatter(s['x'][0]/1000, s['y'][0]/1000, color='black', s=18, zorder=5)
        if s['impact']:
            ax.scatter(s['x'][-1]/1000, s['y'][-1]/1000, marker='x', color='red', s=45, zorder=6, label='Impact')
            ax.legend(fontsize=8)
        ax.set_title(f"{name}\ne = {s['th']['e']:.2f}", fontsize=10)
    axes.flat[-1].axis('off')
    fig.suptitle('Changing the initial tangential velocity at 400 km altitude')
    save_figure(fig, 'trajectory_comparison.png')
    return solutions

# ------------------------------------------------------------
# 5. Investigation: conservation laws
# ------------------------------------------------------------
def conservation_investigation(circular, elliptical):
    """Plot the fractional drift in specific energy and angular momentum."""
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    rows = []
    for name, s in [('Circular', circular), ('Elliptical', elliptical)]:
        # Use |E0| because bound orbital energies are negative.
        energy_error = np.abs(s['energy']-s['energy'][0])/abs(s['energy'][0])
        # The floor is only for log plotting; it does not alter the data.
        axes[0].semilogy(s['t']/60, np.maximum(energy_error, 1e-16), label=name)
        axes[1].semilogy(s['t']/60, np.maximum(s['h_error'], 1e-16), label=name)
        rows.append(dict(case=name, duration_min=s['t'][-1]/60,
                         max_relative_energy_drift=np.max(energy_error),
                         max_relative_angular_momentum_drift=np.max(s['h_error'])))
        print(f"{name}: max relative energy drift={np.max(energy_error):.2e}; max angular momentum drift={np.max(s['h_error']):.2e}")
    write_csv('conservation_results.csv', rows)
    axes[0].set_ylabel('Relative energy drift')
    axes[1].set_ylabel('Relative angular momentum drift')
    axes[1].set_xlabel('Time (min)')
    for ax in axes:
        ax.grid(alpha=.3, which='both')
        ax.legend()
    fig.suptitle('Conservation of specific orbital energy and angular momentum')
    save_figure(fig, 'conservation.png')

# ------------------------------------------------------------
# 6. Investigation: numerical integration methods and tolerances
# ------------------------------------------------------------
def method_investigation():
    """Compare solvers on the same ten-orbit circular initial-value problem."""
    methods = ['RK23', 'RK45', 'DOP853']
    tolerances = [1e-5, 1e-7, 1e-9]
    rows = []
    for method in methods:
        for tol in tolerances:
            s = simulate(BASE_ALTITUDE, method=method, rtol=tol, orbits=10, samples=5000)
            rows.append(dict(method=method, rtol=tol, atol=tol*1e-2,
                             function_evaluations=s['nfev'], accepted_steps=s['steps'],
                             period_relative_error=s['period_error'],
                             max_relative_energy_drift=s['energy_rel'],
                             max_relative_angular_momentum_drift=np.max(s['h_error']),
                             max_radius_error_m=np.max(np.abs(s['r']-s['th']['r0']))))
    write_csv('solver_comparison.csv', rows)
    print('\nSOLVER COMPARISON (10 theoretical periods)')
    for row in rows:
        print(f"{row['method']:6s} rtol={row['rtol']:.2e}  nfev={row['function_evaluations']:6d}  period error={row['period_relative_error']:.2e}  energy drift={row['max_relative_energy_drift']:.2e}")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    for method in methods:
        subset = [r for r in rows if r['method']==method]
        tol = [r['rtol'] for r in subset]
        axes[0].loglog(tol, [max(r['period_relative_error'], 1e-16) for r in subset], 'o-', label=method)
        axes[1].loglog(tol, [max(r['max_relative_energy_drift'], 1e-16) for r in subset], 'o-', label=method)
        axes[2].loglog(tol, [r['function_evaluations'] for r in subset], 'o-', label=method)
    for ax, label in zip(axes, ['Relative period error', 'Maximum relative energy drift', 'RHS function evaluations']):
        ax.set_xlabel('Relative tolerance (rtol)')
        ax.set_ylabel(label)
        ax.grid(alpha=.3, which='both')
        ax.invert_xaxis()
        ax.legend()
    fig.suptitle('Accuracy and computational cost over ten circular orbits')
    save_figure(fig, 'solver_comparison.png')

# ------------------------------------------------------------
# 7. Animation
# ------------------------------------------------------------
def create_animation(s):
    """Save a GIF of one elliptical orbit using equally spaced times."""
    # Select one theoretical period from the already integrated solution.
    end = np.searchsorted(s['t'], s['th']['period'])
    indices = np.linspace(0, end, 90, dtype=int)
    x, y = s['x'][indices]/1000, s['y'][indices]/1000
    fig, ax = plt.subplots(figsize=(5, 5))
    orbit_axes(ax)
    ax.plot(s['x']/1000, s['y']/1000, '--', color='grey', alpha=.6)
    trail, = ax.plot([], [], color='darkorange', linewidth=2)
    satellite, = ax.plot([], [], 'o', color='darkorange', markersize=6)
    title = ax.set_title('Elliptical orbit')
    ax.autoscale_view()
    fig.tight_layout()
    def update(frame):
        # set_data updates existing artists rather than drawing new ones.
        trail.set_data(x[:frame+1], y[:frame+1])
        satellite.set_data([x[frame]], [y[frame]])
        title.set_text(f"Elliptical orbit | t = {s['t'][indices[frame]]/60:.2f} min")
        return trail, satellite, title
    animation = FuncAnimation(fig, update, frames=len(indices), interval=70, blit=False)
    animation.save(OUT/'elliptical_orbit.gif', writer=PillowWriter(fps=14), dpi=90)
    plt.close(fig)


def main():
    """Run all investigations in sequence and save their outputs."""
    OUT.mkdir(exist_ok=True)
    circular = altitude_investigation()
    cases = trajectory_investigation()
    elliptical = cases['Elliptical']
    conservation_investigation(circular, elliptical)
    method_investigation()
    create_animation(elliptical)
    print(f"\nAll graphs, CSV tables and animation saved to: {OUT.resolve()}")

# This condition runs main only when the script is executed directly.
if __name__ == '__main__':
    main()
