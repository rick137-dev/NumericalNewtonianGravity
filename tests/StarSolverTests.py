import unittest

import numpy as np

from simulation.Solver import SystemSolver
from simulation.Star import Star
from simulation.StarSystem import StarSystem


class SolverTests(unittest.TestCase):
    def test_free_motion(self):
        system = StarSystem()
        system.addStar(Star([1, 2], [-3, 4], 1))

        #With no other stars, position changes linearly and velocity is constant.
        for method in ("Euler", "Midpoint", "RK4", "SymplecticEuler", "VelocityVerlet"):
            with self.subTest(method=method):
                _, states = system.calculateTrajectories(0.1, 1, method)
                np.testing.assert_allclose(states[-1], [-2, 6, -3, 4])

    def test_two_stars_merge(self):
        system = StarSystem(merge_distance=0.1)
        system.addStars([
            Star([0, 0], [1, 2], 2),
            Star([0.01, 0], [-1, 0], 3),
        ])
        state, masses = SystemSolver.getInitialState(system)

        self.assertTrue(system.enforceMergeEvent(0, state, masses))
        np.testing.assert_allclose(masses, [5, 0])
        np.testing.assert_allclose(state[:2], [0.006, 0])
        np.testing.assert_allclose(state[4:6], [-0.2, 0.8])
        np.testing.assert_allclose(state[6:], [0, 0])


if __name__ == "__main__":
    unittest.main()
