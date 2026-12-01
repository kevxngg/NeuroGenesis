"""Known-signal and corruption tests for the independent reversible synthase checks."""
import math
import unittest
from validate_coupled import F
from validate_shuttle_enzymes import (R, check_reversible_synthase, reversible_synthase_rate,
                                      synthase_affinity)

VM = 2e-16
P = dict(matrix_volume=VM, h_per_atp=8 / 3, synthase_kh=1e-4, synthase_kd=0.1, synthase_kp=0.1, synthase_kt=0.1,
         synthase_g0=-30500.0, synthase_href=1e-4, synthase_max=5e-15, temperature_k=279.45)


def row(atp=2.0, adp=0.5, pi=3.0, hm=1e-4, ho=1e-4, psi=0.15, rate=None):
    r = dict(matrix_ATP=atp * VM, matrix_ADP=adp * VM, matrix_Pi=pi * VM, matrix_water=55000 * VM, psi=psi)
    if rate is None:
        f, b = reversible_synthase_rate(r, P, ho, hm, psi)
        rate = f - b
    r['synth_rate'] = rate
    return r


def pmf(hm, ho, psi):
    return psi + R * P['temperature_k'] / F * math.log(ho / hm)


class SynthaseChecks(unittest.TestCase):
    def test_equilibrium_potential_gives_zero_net_flux(self):
        rt = R * P['temperature_k']
        a0 = synthase_affinity(row(psi=0.0), P, 1e-4, 1e-4, pmf(1e-4, 1e-4, 0.0))
        psi_eq = -a0 / (P['h_per_atp'] * F)
        f, b = reversible_synthase_rate(row(psi=psi_eq), P, 1e-4, 1e-4, psi_eq)
        self.assertLess(abs(f - b), 1e-9 * f)
        self.assertLess(abs(synthase_affinity(row(psi=psi_eq), P, 1e-4, 1e-4, pmf(1e-4, 1e-4, psi_eq))), 1e-6 * rt)

    def test_signs_follow_the_affinity(self):
        for psi, sign in ((0.3, 1), (0.0, -1)):
            r = row(psi=psi)
            self.assertEqual(math.copysign(1, r['synth_rate']), sign)
            check_reversible_synthase(r, P, 1e-4, 1e-4, pmf(1e-4, 1e-4, psi))

    def test_detailed_balance_matches_exp_affinity(self):
        r = row(psi=0.12, ho=3e-4)
        f, b = reversible_synthase_rate(r, P, 3e-4, 1e-4, 0.12)
        a = synthase_affinity(r, P, 3e-4, 1e-4, pmf(1e-4, 3e-4, 0.12))
        self.assertAlmostEqual(math.log(f / b), a / (R * P['temperature_k']), places=9)

    def test_corrupted_rate_or_wrong_direction_is_rejected(self):
        good = row(psi=0.3)
        bad = dict(good, synth_rate=good['synth_rate'] * 1.001)
        with self.assertRaises(ValueError):
            check_reversible_synthase(bad, P, 1e-4, 1e-4, pmf(1e-4, 1e-4, 0.3))
        flipped = dict(good, synth_rate=-good['synth_rate'])
        with self.assertRaises(ValueError):
            check_reversible_synthase(flipped, P, 1e-4, 1e-4, pmf(1e-4, 1e-4, 0.3))

    def test_missing_atp_allows_only_synthesis(self):
        f, b = reversible_synthase_rate(row(atp=0.0, psi=0.0), P, 1e-4, 1e-4, 0.0)
        self.assertEqual(b, 0.0)
        self.assertGreater(f, 0.0)
        self.assertIsNone(synthase_affinity(row(atp=0.0, psi=0.0), P, 1e-4, 1e-4, 0.0))


class StudyRules(unittest.TestCase):
    def test_audit_flags_synthesis_against_the_real_affinity(self):
        from validate_synthase import thermodynamic_audit
        p = dict(P, ims_volume=1e-16)
        base = dict(matrix_ATP=2.0 * VM, matrix_ADP=0.02 * VM, matrix_Pi=0.02 * VM, matrix_water=55000 * VM,
                    matrix_H=1e-4 * VM, ims_H=1e-4 * 1e-16, psi=0.2)
        # Real dG_h is far below -50 kJ/mol here, so 0.2 V cannot drive synthesis.
        rows = [dict(base, synth_rate=1e-16), dict(base, synth_rate=-1e-16), dict(base, synth_rate=0.0)]
        audit = thermodynamic_audit(rows, p)
        self.assertEqual((audit['samples'], audit['against_affinity']), (2, 1))
        self.assertLess(audit['most_negative_affinity_j_mol'], 0)

    def test_registered_components_and_status(self):
        from validate_synthase import evaluate
        from validate_supply import primary_status
        mk = lambda end, mx, d, msyn=1e-18: dict(rest_atp=dict(end=end, max=mx), min_synth_rate_rest=msyn,
                                                delta={k: {0.35: 1.0, 2.0: 0.9, 10.0: d} for k in ('Na_i', 'K_o')})
        pairs = dict(fixed=mk(2.0, 2.0, 0.8), reversible=mk(1.5, 2.0, 0.9), rev_no_o2=mk(0.1, 1.0, 1.2, -1e-17))
        comp, sec = evaluate(pairs)
        self.assertEqual(primary_status(comp, True), 'supported')
        self.assertTrue(sec['H1_reversible_below_fixed'] and sec['M_hydrolysis_without_o2'])
        pairs['reversible'] = mk(0.5, 2.0, 1.1)
        comp, _ = evaluate(pairs)
        self.assertEqual(primary_status(comp, True), 'not_supported')
        pairs['reversible'] = mk(None, 2.0, None)
        comp, sec = evaluate(pairs)
        self.assertEqual(primary_status(comp, True), 'indeterminate')
        self.assertIsNone(sec['H1_reversible_below_fixed'])


class InitialState(unittest.TestCase):
    def test_only_derived_rates_may_differ_at_time_zero(self):
        from validate_synthase import check_initial_state
        a = dict(ATP=1.0, synth_rate=0.0, food_rate=2.0, matrix_ATP=0.0)
        check_initial_state(a, dict(a, synth_rate=1e-24, food_rate=2.0000001))
        with self.assertRaises(ValueError):
            check_initial_state(a, dict(a, matrix_ATP=1e-30))


if __name__ == '__main__':
    unittest.main()
