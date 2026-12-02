"""Known-signal and corruption tests for the stochastic calyx validator."""
import math
import unittest
from validate_release import integrate, F
from validate_stochastic import SplitMix64, simulate, check_trace, evaluate, status, ATP


def params(stochastic=True):
    return dict(temperature_k=297.15, ca_out=2.0, ca_rest=1e-5, p_channel=0.15e-12 / (4 * F), cluster_channels=18.0,
                bouton_channels=30.0, coupling_m=19e-9, diffusion_m2_s=2.2e-10, buffers=[ATP],
                volume_m3=2 / 3 * math.pi * (300e-9) ** 3, fixed_ratio=40.0, extrusion_s=820.0, refill_s=5.0,
                kon=1e5, koff=4000.0, b=0.5, f=31.3, l_plus=2e-4, clamp=False, stochastic=stochastic, dt_s=1e-6,
                pulses=[5e-5, 2.5e-4])


VOLTS = [0.0 if 50 <= i < 150 else -0.065 for i in range(401)]


def rows_for(p, seed):
    states, opens = simulate(p, VOLTS, p['dt_s'], seed)
    cols = ['m', 'ca_res'] + [f'x{i}' for i in range(6)] + ['empty', 'released', 'entered', 'extruded']
    return [dict(zip(cols, x), time_s=i * p['dt_s'], v=v, open=n) for i, (v, x, n) in enumerate(zip(VOLTS, states, opens))]


class Generator(unittest.TestCase):
    def test_reference_sequence(self):
        r = SplitMix64(0)
        self.assertEqual(r.next_u64(), 0xE220A8397B1DCDAF)
        self.assertEqual(r.next_u64(), 0x6E789E6AA1B965F4)


class Simulation(unittest.TestCase):
    def test_mean_field_matches_the_v023_integrator(self):
        p = params(stochastic=False)
        states, _ = simulate(p, VOLTS, 1e-6, None)
        ref = integrate(p, VOLTS, 1e-6)
        for a, b in zip(states[-1], ref[-1]):
            self.assertAlmostEqual(a, b, delta=1e-15 * max(1.0, abs(b)))

    def test_seeds_change_channels_and_traces_validate(self):
        p = params()
        a, b = rows_for(p, 1), rows_for(p, 2)
        self.assertNotEqual([r['open'] for r in a], [r['open'] for r in b])
        check_trace('t', 1, p, a)
        bad = [dict(r) for r in a]
        bad[120]['open'] += 1
        with self.assertRaises(ValueError):
            check_trace('t', 1, p, bad)
        with self.assertRaises(ValueError):
            check_trace('t', 2, p, a)


class Rules(unittest.TestCase):
    def test_registered_rules(self):
        ca = {'ca050': 0.5, 'ca075': 0.75, 'ca100': 1.0}
        base = {'ca050': [0.5 ** 3.6 * 0.2] * 3, 'ca075': [0.75 ** 3.6 * 0.2] * 3, 'ca100': [0.2] * 3,
                'ca150': [0.3] * 3, 'ca200': [0.3] * 3, 'egta10': [0.15] * 3, 'bapta10': [0.01] * 3,
                'clamp100': [0.15] * 3}
        q2 = {k: [v[0] * 1.5] * 3 for k, v in base.items()}
        c = evaluate(base, q2, ca)
        self.assertAlmostEqual(c['E1_egta_inhibition'], 0.5)
        self.assertTrue(c['E1_supported'] and c['E2_supported'] and c['E3_supported'] and c['E4_supported'])
        self.assertEqual(status(c, True, True), 'supported')
        self.assertEqual(status(c, False, True), 'unverified')
        base['egta10'] = [0.29] * 3
        c = evaluate(base, q2, ca)
        self.assertFalse(c['E1_supported'])
        self.assertEqual(status(c, True, True), 'not_supported')


if __name__ == '__main__':
    unittest.main()
