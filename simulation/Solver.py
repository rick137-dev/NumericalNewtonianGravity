import numpy as np
from scipy.integrate import solve_ivp



class SystemSolver:

    @staticmethod
    def generalSolver(starSystem, step_size, end_time, method = "RKScipy", absolute_tolerance = 1e-6, relative_tolerance = 1e-3):
        assert method in ("RKScipy", "RkScipy", "Euler", "Midpoint", "VelocityVerlet"), "Method name not found!"

        if method == "Euler":
            return SystemSolver.solveEulerMethod(starSystem,step_size,end_time)
        elif method == "Midpoint":
            return SystemSolver.solveMidpointMethod(starSystem,step_size,end_time)
        elif method == "VelocityVerlet":
            return SystemSolver.solveVelocityVerletMethod(starSystem, step_size, end_time)
        else:
            return SystemSolver.solveRungeKuttaScipy(starSystem, step_size, end_time,absolute_tolerance, relative_tolerance)

    @staticmethod
    def getTimeGrid(step_size, end_time):
        """Include the endpoint, shortening the last step if needed."""
        if not np.isfinite(step_size) or step_size <= 0:
            raise ValueError("step_size must be finite and positive")
        if not np.isfinite(end_time) or end_time < 0:
            raise ValueError("end_time must be finite and nonnegative")
        times = np.arange(0, end_time, step_size)
        return np.append(times[times < end_time], end_time)

    @staticmethod
    def getInitialState(starSystem):
        Y_0 = []
        masses = []

        for star in starSystem.getStars():
            masses.append(star.getMass())

        for star in starSystem.getStars():
            pos_x, pos_y = star.getPosition()
            Y_0.append(pos_x)
            Y_0.append(pos_y)

        for star in starSystem.getStars():
            vel_x, vel_y = star.getVelocity()
            Y_0.append(vel_x)
            Y_0.append(vel_y)

        Y_0 = np.array(Y_0, dtype=float)
        masses = np.array(masses, dtype=float)

        return Y_0 , masses


    @staticmethod
    def solveEulerMethod(starSystem, step_size, end_time):
        trajectory = []
        Y_0 , masses = SystemSolver.getInitialState(starSystem)

        trajectory.append(Y_0)

        times = SystemSolver.getTimeGrid(step_size, end_time)


        for time, next_time in zip(times[:-1], times[1:]):
            h = next_time - time
            Y = trajectory[-1]
            Y_new = Y + h*starSystem.getSystemDerivative(time, Y, masses)
            trajectory.append(Y_new)

        return times , trajectory



    #This method uses 1 midpoint, so it is equivalent to Runge Kutta 2
    @staticmethod
    def solveMidpointMethod(starSystem, step_size, end_time):
        trajectory = []
        Y_0, masses = SystemSolver.getInitialState(starSystem)

        trajectory.append(Y_0)

        times = SystemSolver.getTimeGrid(step_size, end_time)

        for time, next_time in zip(times[:-1], times[1:]):
            h = next_time - time
            Y = trajectory[-1]
            slope_start = starSystem.getSystemDerivative(time,Y, masses)
            time_midpoint = time + h/2
            Y_midpoint = Y + h*slope_start/2
            slope_midpoint = starSystem.getSystemDerivative(time_midpoint, Y_midpoint, masses)
            Y_new = Y + h*slope_midpoint
            trajectory.append(Y_new)


        return times, trajectory

    #This method updates positions first, then uses both accelerations to update velocities
    @staticmethod
    def solveVelocityVerletMethod(starSystem, step_size, end_time):
        trajectory = []
        Y_0, masses = SystemSolver.getInitialState(starSystem)

        trajectory.append(Y_0)

        times = SystemSolver.getTimeGrid(step_size, end_time)
        if len(times) == 1:
            return times, trajectory

        L = Y_0.size // 2
        acceleration_start = starSystem.getSystemDerivative(times[0], Y_0, masses)[L:]

        for time, next_time in zip(times[:-1], times[1:]):
            h = next_time - time
            Y = trajectory[-1]
            Y_new = Y.copy()
            Y_new[:L] += h*(Y[L:] + h*acceleration_start/2)
            acceleration_end = starSystem.getSystemDerivative(next_time, Y_new, masses)[L:]
            Y_new[L:] += h*(acceleration_start + acceleration_end)/2
            trajectory.append(Y_new)

            #Reuse the acceleration at the end of this step for the next step
            acceleration_start = acceleration_end

        return times, trajectory

    #Scipy solve_ivp uses by default Runge Kutta 4-5, using standard order 5 and an extra order for adaptive step size
    @staticmethod
    def solveRungeKuttaScipy(starSystem, step_size, end_time,absolute_tolerance, relative_tolerance):

        Y_0 , masses = SystemSolver.getInitialState(starSystem)

        return solve_ivp(fun=lambda t, y: starSystem.getSystemDerivative(t, y, masses),t_span = [0,end_time],y0 = Y_0, atol = absolute_tolerance, rtol = relative_tolerance, max_step=step_size)







