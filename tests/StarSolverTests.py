import unittest

import numpy as np

from simulation.Solver import SystemSolver
from simulation.Star import Star
from simulation.StarSystem import StarSystem


class StarTests(unittest.TestCase):
    def test_initial_values_and_setters(self):
        star = Star([1, 2], [3, 4], "2.5")
        self.assertEqual(star.getPosition(), [1, 2])
        self.assertEqual(star.getVelocity(), [3, 4])
        self.assertIsInstance(star.getMass(), float)
        self.assertEqual(star.getMass(), 2.5)

        star.setPosition([-1, 0])
        star.setVelocity([0, -4])
        self.assertEqual(star.getPosition(), [-1, 0])
        self.assertEqual(star.getVelocity(), [0, -4])


class SolverTests(unittest.TestCase):
    fixed_step_methods = ("Euler", "Midpoint", "VelocityVerlet")

    def test_free_motion_at_every_saved_time(self):
        system = StarSystem()
        system.addStar(Star([1, 2], [-3, 4], 1))

        for method in (*self.fixed_step_methods, "RKScipy", "RkScipy"):
            with self.subTest(method=method):
                result = system.calculateTrajectories(0.1, 1.03, method)
                if method in self.fixed_step_methods:
                    times, states = result
                    np.testing.assert_allclose(times, [*np.arange(11)/10, 1.03])
                else:
                    self.assertTrue(result.success, result.message)
                    times, states = result.t, result.y.T
                    self.assertLessEqual(np.max(np.diff(times)), 0.1 + 1e-12)
                self.assertEqual(times[0], 0)
                self.assertEqual(times[-1], 1.03)
                expected = [[1 - 3*t, 2 + 4*t, -3, 4] for t in times]
                np.testing.assert_allclose(states, expected, atol=1e-12)

    def test_two_body_circular_orbit(self):
        system = StarSystem()
        system.addStars([Star([-1, 0], [0, -0.5], 1), Star([1, 0], [0, 0.5], 1)])
        end_time = 2
        x, y = np.cos(end_time/2), np.sin(end_time/2)
        expected = [-x, -y, x, y, y/2, -x/2, -y/2, x/2]

        for method, tolerance in (("Euler", 0.005), ("Midpoint", 1e-5), ("VelocityVerlet", 1e-5)):
            with self.subTest(method=method):
                _, states = system.calculateTrajectories(0.01, end_time, method)
                np.testing.assert_allclose(states[-1], expected, atol=tolerance, rtol=0)

        result = system.calculateTrajectories(0.01, end_time)
        self.assertTrue(result.success, result.message)
        np.testing.assert_allclose(result.y[:, -1], expected, atol=1e-8, rtol=0)

    def test_zero_duration(self):
        system = StarSystem()
        system.addStar(Star([1, 2], [3, 4], 1))
        for method in self.fixed_step_methods:
            with self.subTest(method=method):
                times, states = system.calculateTrajectories(0.1, 0, method)
                np.testing.assert_array_equal(times, [0])
                np.testing.assert_array_equal(states, [[1, 2, 3, 4]])

    def test_time_grid_rejects_invalid_inputs(self):
        for step, end_time in ((0, 1), (-1, 1), (np.inf, 1), (np.nan, 1),
                               (0.1, -1), (0.1, np.inf), (0.1, np.nan)):
            with self.subTest(step=step, end_time=end_time):
                with self.assertRaises(ValueError):
                    SystemSolver.getTimeGrid(step, end_time)

    def test_unknown_method(self):
        with self.assertRaisesRegex(AssertionError, "Method name not found"):
            SystemSolver.generalSolver(StarSystem(), 0.1, 1, "unknown")


class StarSystemTests(unittest.TestCase):
    def test_add_stars_and_pack_initial_state(self):
        system = StarSystem()
        self.assertEqual(system.getStarCount(), 0)
        first = Star([1, 2], [3, 4], 5)
        second = Star([6, 7], [8, 9], 10)
        system.addStar(first)
        system.addStars([second])

        self.assertEqual(system.getStars(), [first, second])
        self.assertEqual(system.getStarCount(), 2)
        state, masses = SystemSolver.getInitialState(system)
        np.testing.assert_array_equal(state, [1, 2, 6, 7, 3, 4, 8, 9])
        np.testing.assert_array_equal(masses, [5, 10])

    def test_update_trajectories_after_editing_initial_conditions(self):
        system = StarSystem()
        star = Star([0, 0], [1, 0], 1)
        system.addStar(star)
        self.assertIsNone(system.getCurrentTrajectories())
        system.updateTrajectories(0.25, 1, method="Euler")
        np.testing.assert_allclose(system.getCurrentTrajectories()[1][-1], [1, 0, 1, 0])

        star.setPosition([2, 3])
        star.setVelocity([0, -2])
        system.updateTrajectories(0.25, 1, method="VelocityVerlet")
        np.testing.assert_allclose(system.getCurrentTrajectories()[1][-1], [2, 1, 0, -2])

    def test_softened_gravity(self):
        system = StarSystem(gravitational_constant=2, distance_epsilon=2)
        system.addStars([Star([0, 0], [0, 0], 3), Star([2, 0], [0, 0], 5)])
        state, masses = SystemSolver.getInitialState(system)

        self.assertAlmostEqual(system.getCubedDistance([0, 0], [2, 0]), 8**1.5)
        expected = [0, 0, 0, 0, 20/8**1.5, 0, -12/8**1.5, 0]
        np.testing.assert_allclose(system.getSystemDerivative(0, state, masses), expected)

    def test_zero_mass_star_has_no_gravitational_interaction(self):
        system = StarSystem()
        state = np.array([0, 0, 1, 0, 0, 0, 2, 3])
        masses = np.array([2, 0])
        np.testing.assert_array_equal(
            system.getSystemDerivative(0, state, masses),
            [0, 0, 2, 3, 0, 0, 0, 0],
        )

    def test_derivative_rejects_invalid_state_or_mass_lengths(self):
        system = StarSystem()
        with self.assertRaisesRegex(ValueError, "divisible by 4"):
            system.getSystemDerivative(0, np.zeros(3), np.ones(1))
        with self.assertRaisesRegex(ValueError, "Masses must have length 2"):
            system.getSystemDerivative(0, np.zeros(8), np.ones(1))

    def test_coincident_stars_skip_mutual_force(self):
        system = StarSystem()
        system.addStars([
            Star([0, 0], [1, 2], 2),
            Star([0, 0], [-1, 0], 3),
            Star([1, 0], [0, 0], 4),
        ])
        state, masses = SystemSolver.getInitialState(system)

        with np.errstate(divide="raise", invalid="raise"):
            derivative = system.getSystemDerivative(0, state, masses)

        np.testing.assert_allclose(derivative, [1, 2, -1, 0, 0, 0, 4, 0, 4, 0, -5, 0])


if __name__ == "__main__":
    unittest.main()
