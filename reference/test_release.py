"""Known-signal and corruption tests for the presynaptic release validator."""
import math
import unittest
from validate_release import (F, R, gate_rates, ghk, initial_state, integrate, check_arm, slope, evaluate,
                              status, total_ca)


def params(clamp=False):
    return dict(temperature_k=279.45, ca_out=2.0, ca_rest=5e-5, p_channel=0.3e-12 / (4 * F), cluster_channels=3.0,
                bouton_channels=30.0, coupling_m=20e-9, diffusion_m2_s=2.2e-10, buffers=[(0.2, 1e5, 1e4)],
                volume_m3=2 / 3 * math.pi * (300e-9) ** 3, fixed_ratio=40.0, extrusion_s=820.0, refill_s=5.0,
                kon=1e5, koff=4000.0, b=0.5, f=31.3, l_plus=2e-4, clamp=clamp, dt_s=1e-6, steps=400.0,
                failure='none', pulses=[5e-5, 2.5e-4])


def rows_for(p):
    volts = [0.02 if 50 <= i < 150 else -0.065 for i in range(int(p['steps']) + 1)]
    xs = integrate(p, volts, p['dt_s'])
    cols = ['m', 'ca_res'] + [f'x{i}' for i in range(6)] + ['empty', 'released', 'entered', 'extruded']
    from validate_release import sensor_ca
    rows = []
    for i, (v, x) in enumerate(zip(volts, xs)):
        r = dict(zip(cols, x), time_s=i * p['dt_s'], v=v)
        r['ca_sensor'] = sensor_ca(p, x[0], x[1], v)
        r['i_single'] = ghk(p['p_channel'], v, x[1], p['ca_out'], p['temperature_k'])
        r['release_rate'] = sum(p['l_plus'] * p['f'] ** k * x[2 + k] for k in range(6))
        rows.append(r)
    return rows


class Equations(unittest.TestCase):
    def test_gate_and_ghk_known_values(self):
        self.assertAlmostEqual(gate_rates(0.0)[0], 1780.0)
        self.assertAlmostEqual(gate_rates(0.0)[1], 140.0)
        p, ci, co, t = 1e-19, 5e-5, 2.0, 279.45
        self.assertAlmostEqual(ghk(p, 0.0, ci, co, t) / (p * 2 * F * (ci - co)), 1.0, places=12)
        e = R * t / (2 * F) * math.log(co / ci)
        self.assertLess(abs(ghk(p, e, ci, co, t)), 1e-30)

    def test_initial_sensor_obeys_detailed_balance(self):
        p = params()
        x = initial_state(p, -0.065)
        self.assertAlmostEqual(sum(x[2:8]), 1.0, places=14)
        self.assertGreater(x[2], x[3])

    def test_power_law_slope_is_recovered(self):
        self.assertAlmostEqual(slope([(c, 3 * c ** 3.7) for c in (0.5, 0.75, 1.0)]), 3.7, places=12)


class ArmChecks(unittest.TestCase):
    def test_clean_arm_passes_and_corruption_fails(self):
        p = params()
        rows = rows_for(p)
        check_arm('t', p, rows)
        self.assertGreater(rows[-1]['released'], 0)
        bad = [dict(r) for r in rows]
        bad[200]['released'] *= 1.001
        with self.assertRaises(ValueError):
            check_arm('t', p, bad)
        bad = [dict(r) for r in rows]
        bad[300]['x2'] += 1e-6
        with self.assertRaises(ValueError):
            check_arm('t', p, bad)

    def test_mass_balance_of_reference_integration(self):
        p = params()
        rows = rows_for(p)
        r = rows[-1]
        bal = total_ca(p, rows[0]['ca_res']) + r['entered'] - r['extruded'] - total_ca(p, r['ca_res'])
        self.assertLess(abs(bal), 1e-9 * r['entered'])


class ArmIdentity(unittest.TestCase):
    def registered(self):
        from validate_release import ARMS
        base = params()
        out = {}
        for n in ARMS:
            p = dict(base, buffers=list(base['buffers']))
            p['ca_out'] = {'ca050': 0.5, 'ca075': 0.75, 'ca100': 1.0, 'ca150': 1.5, 'clamp100': 1.0,
                           'ca100_half': 1.0}.get(n, 2.0)
            if n == 'egta10':
                p['buffers'].append((10.0, 1.05e4, 0.735))
            if n == 'bapta10':
                p['buffers'].append((10.0, 4.2e5, 29.4))
            p['clamp'] = n == 'clamp100'
            if n == 'ca100_half':
                p['dt_s'], p['steps'] = base['dt_s'] / 2, base['steps'] * 2
            out[n] = p
        return out

    def test_registered_arms_pass_and_mislabelled_arms_fail(self):
        from validate_release import check_identity
        good = self.registered()
        check_identity(good)
        for name, change in (('egta10', dict(buffers=[(0.2, 1e5, 1e4)])), ('ca050', dict(ca_out=1.0)),
                             ('clamp100', dict(clamp=False)), ('ca100_half', dict(dt_s=1e-6))):
            bad = {n: dict(p) for n, p in good.items()}
            bad[name].update(change)
            with self.assertRaises(ValueError):
                check_identity(bad)


class Rules(unittest.TestCase):
    def ends(self, q050, q075, q100, ppr100=1.2, ppr200=1.0, bapta=0.2, egta=0.9, clamp=0.8):
        q200 = 1.0
        return dict(ca050=dict(Q1=q050), ca075=dict(Q1=q075), ca100=dict(Q1=q100, PPR=ppr100),
                    ca150=dict(Q1=0.9), ca200=dict(Q1=q200, PPR=ppr200), egta10=dict(Q1=egta * q200),
                    bapta10=dict(Q1=bapta * q200), clamp100=dict(Q1=q100, PPR=clamp))

    def test_registered_rules(self):
        c = evaluate(self.ends(0.5 ** 3.8, 0.75 ** 3.8, 1.0))
        self.assertTrue(c['C1_supported'] and c['C2_supported'] and c['C3_supported'] and c['C4_supported'])
        self.assertEqual(status(c, True, True), 'supported')
        self.assertEqual(status(c, False, True), 'unverified')
        c = evaluate(self.ends(0.5 ** 2.0, 0.75 ** 2.0, 1.0, ppr100=0.9, bapta=0.7, clamp=1.1))
        self.assertFalse(c['C1_supported'] or c['C2_supported'] or c['C3_supported'] or c['C4_supported'])
        self.assertEqual(status(c, True, True), 'not_supported')


if __name__ == '__main__':
    unittest.main()
