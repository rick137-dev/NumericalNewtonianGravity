# Numerical Newtonian Gravity

A Python desktop app for simulating Newtonian gravity in two dimensions. Add stars, set their masses and initial positions and velocities, and choose a numerical solver. The app computes the trajectories before opening a separate Pygame playback window.

The playback camera follows the center of mass and zooms out to keep the stars visible. The grid shows the current distance scale in simulation units. Each star's on-screen radius grows with its mass, within a range of 2 to 24 pixels.

## Ordinary differential equations

An ordinary differential equation (ODE) relates an unknown function to its derivatives with respect to one independent variable. Here the independent variable is time. A system can have many dependent variables, such as the two position and two velocity components of every star.

An **initial value problem** specifies both the derivative rule and the starting state:

$$
\frac{d\mathbf{Y}}{dt}=f(t,\mathbf{Y}), \qquad \mathbf{Y}(0)=\mathbf{Y}_0.
$$

The derivative function tells the solver how the state is changing at a given instant. A numerical integrator evaluates that function to approximate the state at successive times. The order of a fixed-step method describes how its accumulated error scales with the step size on a fixed time interval when the solution is sufficiently smooth.

## The gravitational system

For star $i$, let $\mathbf{r}_i=(x_i,y_i)$ be its position, $\mathbf{v}_i=(v_{x,i},v_{y,i})$ its velocity, and $m_i$ its constant mass. Newton's second law turns the sum of gravitational forces on the star into a second-order position equation. Introducing velocity gives two first-order vector equations per star:

$$
\frac{d\mathbf{r}_i}{dt}=\mathbf{v}_i,
\qquad
\frac{d\mathbf{v}_i}{dt}
=G\sum_{j\ne i}m_j
\frac{\mathbf{r}_j-\mathbf{r}_i}
{\left(\|\mathbf{r}_j-\mathbf{r}_i\|^2+\varepsilon^2\right)^{3/2}}.
$$

With $\varepsilon=0$, a separated pair contributes the usual inverse-square acceleration directed toward the other star. A positive softening length $\varepsilon$ reduces the acceleration at very short distances. The app uses $G=1$ and $\varepsilon=0.1$ in simulation units. When the denominator is zero, the code skips that pair's contribution. Stars keep their individual masses and trajectories throughout the run.

The solver stores all positions first and then all velocities in a NumPy array with $4N$ entries for $N$ stars. It stores the masses separately. Each derivative evaluation sums the contributions from the other stars, so its work grows quadratically with the number of stars.

## Numerical integration methods

The Duration slider sets the simulation end time from 1 to 200 time units in whole-unit increments. It defaults to 200. Euler, Midpoint, and Velocity Verlet use a step of 0.02 time units, shortened if necessary to land on the selected endpoint. SciPy RK45 chooses its own steps up to the same maximum of 0.02.

### Euler

Euler evaluates the derivative at the beginning of each step and uses that slope for the full step:

$$
\mathbf{Y}_{n+1}=\mathbf{Y}_n+h f(t_n,\mathbf{Y}_n).
$$

It takes one derivative evaluation per step and has first-order global accuracy. Orbital energy and trajectory errors can accumulate noticeably over long runs.

### Explicit Midpoint (RK2)

Midpoint uses the starting slope to predict the state halfway through the step. It evaluates a second slope there and uses that slope for the full update:

$$
k_1=f(t_n,\mathbf{Y}_n),\qquad
k_2=f\left(t_n+\frac{h}{2},\mathbf{Y}_n+\frac{h}{2}k_1\right),\qquad
\mathbf{Y}_{n+1}=\mathbf{Y}_n+h k_2.
$$

It takes two derivative evaluations per step and has second-order global accuracy.

### Velocity Verlet

Gravity here depends on position. Velocity Verlet advances positions using the current velocities and accelerations, computes the accelerations at the new positions, then updates velocities using the average of the two accelerations:

$$
\mathbf{r}_{n+1}=\mathbf{r}_n+h\mathbf{v}_n+\frac{h^2}{2}\mathbf{a}_n,
\qquad
\mathbf{v}_{n+1}=\mathbf{v}_n+\frac{h}{2}(\mathbf{a}_n+\mathbf{a}_{n+1}).
$$

The integrator reuses the new acceleration at the start of the next step, so it needs one new acceleration evaluation per step after initialization. It is second order and is symplectic with a constant step size, which makes it well suited to long orbital simulations. It is the default selection in the app.

### SciPy RK45

The app calls SciPy's `solve_ivp` with its default Dormand–Prince RK45 method. The method uses a fifth-order formula to advance the state and a fourth-order estimate to control local error and adapt the step size. The project passes an absolute tolerance of $10^{-6}$ and a relative tolerance of $10^{-3}$. Its saved times can be unevenly spaced, and playback interpolates positions between saved states. [SciPy RK45 documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.RK45.html)

## Project structure

| Path | Role |
| --- | --- |
| [main.py](main.py) | Starts the desktop app. |
| [graphics/app.py](graphics/app.py) | Handles star editing, solver selection, trajectory generation, and playback. |
| [simulation/Star.py](simulation/Star.py) | Stores a star's mass and initial position and velocity. |
| [simulation/StarSystem.py](simulation/StarSystem.py) | Holds the stars and computes gravitational accelerations and state derivatives. |
| [simulation/Solver.py](simulation/Solver.py) | Packs the initial state, selects an integrator, and computes the state history. |
| [tests/StarSolverTests.py](tests/StarSolverTests.py) | Tests the star model, gravitational system, and all four integrators. |
| [requirements.txt](requirements.txt) | Lists NumPy, SciPy, and Pygame. |

## Run locally

Download and extract the project, then open a terminal in the folder containing `main.py`. The project has been tested with Python 3.13.

### Windows (PowerShell)

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe main.py
```

### macOS or Linux

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -r requirements.txt
./.venv/bin/python main.py
```

In the editor, click **+** to add stars and fill in their masses, positions (`X`, `Y`), and velocities (`VX`, `VY`). Pick a solver, set the **Duration** slider, and click **Generate Simulation**. The playback timer runs from zero to the selected duration. Use **Pause** or **Replay** in the playback window, or close the window to end playback.

To run the tests from the project root, use `python -m unittest -v tests.StarSolverTests` with the virtual environment active, or replace `python` with the virtual environment's executable from the commands above.
