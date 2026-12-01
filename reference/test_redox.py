"""Known-case tests for the registered v0.22 redox-gate sensitivity rules."""
import unittest
from validate_coupled import F
from validate_redox import evaluate, gate_cap_v, status


def pairs(a210, a220, a230, bound=(True, True, True)):
    return {c: dict(rest_atp=dict(end=v, max=v), gate_bound=b)
            for c, v, b in zip(('redox_210', 'redox_220', 'redox_230'), (a210, a220, a230), bound)}


class RedoxRules(unittest.TestCase):
    def test_gate_cap_is_energy_over_ten_faraday(self):
        self.assertAlmostEqual(gate_cap_v(220000.0), 220000.0 / (10 * F), places=15)
        self.assertAlmostEqual(gate_cap_v(220000.0), 0.22801, places=5)

    def test_monotone_and_magnitude_classification(self):
        c = evaluate(pairs(1.60, 1.66, 1.72))
        self.assertTrue(c['P1_monotone_increasing'])
        self.assertEqual(c['dependence'], 'gate_dependent')
        self.assertEqual(status(c, True, True), 'supported')
        c = evaluate(pairs(1.660, 1.6601, 1.6602))
        self.assertTrue(c['P1_monotone_increasing'])
        self.assertEqual(c['dependence'], 'gate_insensitive')

    def test_non_monotone_is_not_supported_and_missing_is_indeterminate(self):
        c = evaluate(pairs(1.70, 1.66, 1.72))
        self.assertFalse(c['P1_monotone_increasing'])
        self.assertEqual(status(c, True, True), 'not_supported')
        c = evaluate(pairs(None, 1.66, 1.72))
        self.assertEqual(status(c, True, True), 'indeterminate')

    def test_failed_convergence_or_control_blocks_interpretation(self):
        c = evaluate(pairs(1.60, 1.66, 1.72))
        self.assertEqual(status(c, False, True), 'unverified')
        self.assertEqual(status(c, True, False), 'unverified')
        # A control that was never run cannot support an interpretation.
        self.assertEqual(status(c, True, None), 'unverified')

    def test_gate_bound_requires_every_arm(self):
        c = evaluate(pairs(1.60, 1.66, 1.72, bound=(True, False, True)))
        self.assertFalse(c['P2_all_gate_bound'])


if __name__ == '__main__':
    unittest.main()
