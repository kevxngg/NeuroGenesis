"""Known-signal tests for the v0.27 postsynaptic validator."""
import math
import unittest
from validate_postsynaptic import (convolve_window, evaluate, fit_tau, mg_block, quantal, expected_arm,
                                   AMPA25, NMDA34)


class Rules(unittest.TestCase):
    def test_fit_recovers_exponential(self):
        dt = 1e-6
        s = [(k, -k / 100 if k < 100 else -math.exp(-(k - 100) * dt / 7.5e-4)) for k in range(5000)]
        self.assertAlmostEqual(fit_tau(s, dt), 7.5e-4, delta=1e-12)
        self.assertIsNone(fit_tau([(k, 0.0) for k in range(10)], dt))

    def test_convolution_places_increments_at_their_step(self):
        out = convolve_window([0.0, 0.0, 0.5, 0.75, 0.75], [1.0, 0.5, 0.25], 10.0, 0, 4)
        self.assertEqual([out[k] for k in range(5)], [0.0, 0.0, 5.0, 5.0, 2.5])

    def test_mg_block(self):
        self.assertEqual(mg_block(-0.07, 0.0), 1.0)
        self.assertAlmostEqual(mg_block(-0.07, 1.0), 1 / (1 + math.exp(0.062 * 70) / 3.57), places=15)

    def test_quantal_conserves_occupancy_and_starts_closed(self):
        glu, ampa, nmda, *_ = expected_arm('ampa')
        oa, on = quantal(glu, ampa, nmda, 1e-6, 300)
        self.assertEqual((oa[0], on[0]), (0.0, 0.0))
        self.assertTrue(0 < max(oa) < 1 and 0 < max(on) < 1)

    def test_arm_identities(self):
        self.assertEqual(expected_arm('ampa')[1], AMPA25)
        self.assertAlmostEqual(expected_arm('warm35')[1][0], AMPA25[0] * 2.4)
        self.assertAlmostEqual(expected_arm('ampa')[2][4], NMDA34[4] * 2 ** -0.9)
        self.assertEqual(expected_arm('no_mg')[3:5], (True, 0.0))
        self.assertEqual(expected_arm('half')[5], 'half')

    def test_registered_rules(self):
        c = evaluate(0.75e-3, 0.76e-3, -3e-9, True)
        self.assertTrue(c['converged'] and c['tau_in_window'] and c['peak_in_window'])
        self.assertEqual(c['primary_status'], 'supported')
        self.assertEqual(evaluate(0.5e-3, 0.5e-3, -1e-10, True)['primary_status'], 'not_supported')
        self.assertEqual(evaluate(0.75e-3, 0.8e-3, -3e-9, True)['primary_status'], 'unverified')
        self.assertEqual(evaluate(0.75e-3, 0.75e-3, -3e-9, False)['primary_status'], 'unverified')
        self.assertEqual(evaluate(None, 0.75e-3, -3e-9, True)['primary_status'], 'unverified')


if __name__ == '__main__':
    unittest.main()
