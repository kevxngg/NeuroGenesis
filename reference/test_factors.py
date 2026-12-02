"""Known-signal tests for the one-factor-at-a-time calyx validator."""
import math
import unittest
from validate_factors import grid, v_star, evaluate, status


class Geometry(unittest.TestCase):
    def test_grid_distances(self):
        d = grid()
        self.assertEqual(len(d), 18)
        self.assertAlmostEqual(min(d), 19e-9, delta=1e-21)
        self.assertAlmostEqual(max(d), math.hypot(3 * 35e-9, 19e-9 + 70e-9), delta=1e-21)


class PeakVoltage(unittest.TestCase):
    def test_peak_current_is_the_tail_current_after_a_square_pulse(self):
        # Gates are still open on repolarization and the driving force grows,
        # so the maximal Ca2+ current is the tail current at -65 mV.
        volts = [-0.065] * 50 + [0.0] * 200 + [-0.065] * 300
        self.assertEqual(v_star(volts, 1e-6, dict(ca_rest=1e-5, temperature_k=297.15), 5e-4), -0.065)
        # A depolarization that never repolarizes peaks at 0 mV.
        volts = [-0.065] * 50 + [0.0] * 500
        self.assertEqual(v_star(volts, 1e-6, dict(ca_rest=1e-5, temperature_k=297.15), 5e-4), 0.0)


class Rules(unittest.TestCase):
    def make(self, all_egta):
        q = {'base_ctl': 0.5, 'base_egta': 0.4, 'cur_ctl': 0.3, 'cur_egta': 0.2, 'atp_egta': 0.38,
             'geo_ctl': 0.2, 'geo_egta': 0.1, 'all_ctl': 0.2, 'all_egta': all_egta, 'all_bapta': 0.001,
             'all_ca050': 0.2 * 0.25 ** 3.5, 'all_ca075': 0.2 * 0.375 ** 3.5, 'all_ca100': 0.2 * 0.5 ** 3.5}
        q1 = {k: [v] * 3 for k, v in q.items()}
        q2 = {k: [v * 1.2] * 3 for k, v in q.items()}
        ca = {'all_ca050': 0.5, 'all_ca075': 0.75, 'all_ca100': 1.0}
        return evaluate(q1, q2, ca)

    def test_rules_and_factor_effects(self):
        c = self.make(0.09)
        self.assertAlmostEqual(c['F1_all_egta_inhibition'], 0.55)
        self.assertTrue(c['F1_supported'] and c['F2_supported'] and c['F3_supported'])
        self.assertAlmostEqual(c['factor_effects']['geo'], 0.5 - 0.2)
        self.assertEqual(status(c, True, True), 'supported')
        c = self.make(0.19)
        self.assertFalse(c['F1_supported'])
        self.assertEqual(status(c, True, True), 'not_supported')
        self.assertEqual(status(c, False, True), 'unverified')


if __name__ == '__main__':
    unittest.main()
