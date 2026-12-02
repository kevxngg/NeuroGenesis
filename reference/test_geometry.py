"""Known-signal tests for the study G validator rules."""
import unittest
from validate_geometry import paired, evaluate, status


class Rules(unittest.TestCase):
    def q(self, egta20, egta25, clamp_egta):
        n = 50
        return {'g20_ctl': [0.03] * n, 'g20_egta': [egta20] * n, 'g25_ctl': [0.02] * n, 'g25_egta': [egta25] * n,
                'g20_clamp_ctl': [0.02] * n, 'g20_clamp_egta': [clamp_egta] * n, 'g20_bapta': [1e-5] * n}

    def test_paired_inhibition_and_interval(self):
        r = paired({'c': [1.0, 2.0, 3.0], 't': [0.5, 1.0, 1.5]}, 'c', 't', reps=200)
        self.assertAlmostEqual(r['point'], 0.5)
        self.assertAlmostEqual(r['ci95'][0], 0.5)
        self.assertAlmostEqual(r['ci95'][1], 0.5)

    def test_registered_rules(self):
        c = evaluate(self.q(0.012, 0.009, 0.011))
        self.assertAlmostEqual(c['G1_inhibition_20']['point'], 0.6)
        self.assertTrue(c['G1_supported'] and c['G2_supported'] and c['G3_residual_raises_inhibition'])
        self.assertFalse(c['G4_supported'])
        self.assertEqual(status(c, True), 'supported')
        self.assertEqual(status(c, False), 'unverified')
        c = evaluate(self.q(0.003, 0.009, 0.011))
        self.assertFalse(c['G1_supported'])
        self.assertEqual(status(c, True), 'not_supported')


if __name__ == '__main__':
    unittest.main()
