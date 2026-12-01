"""Known-signal and corruption tests for the real-potential respiratory gates."""
import math
import unittest
from validate_coupled import F
from validate_shuttle_enzymes import (R, check_respiratory_gates, o2_activity, real_nadh_affinity,
                                      real_quinol_affinity, quinol_gate)

T = 279.45
VM, VI = 2e-16, 1e-15
P = dict(matrix_volume=VM, inside_volume_m3=VI, temperature_k=T, nad_energy=220000.0, fad_energy=140000.0,
         respiration_real=1, respiration_quinol_real=1, resp_nad_e0=-0.320, resp_o2_e0=0.818,
         resp_q_e0=0.113, resp_href=1e-4, resp_henry=1.3e-5, resp_henry_t=1500.0, resp_p0=101325.0)
HENRY_T = 1.3e-5 * math.exp(1500 * (1 / T - 1 / 298.15))
UNIT_O2_MOL = HENRY_T * 101325.0 * VI          # O2 amount with activity 1


def row(nad=0.1, nadh=0.1, h=1e-4, o2=UNIT_O2_MOL, q=0.02, qh2=0.02):
    return dict(NAD_m=nad * VM, NADH_m=nadh * VM, matrix_H=h * VM, matrix_water=55000 * VM, O2=o2,
                Q=q * VM, QH2=qh2 * VM)


class RealGates(unittest.TestCase):
    def test_standard_state_gives_standard_affinity(self):
        pmf = 0.15
        a = real_nadh_affinity(row(), P, pmf)
        self.assertAlmostEqual(o2_activity(row(), P), 1.0, places=12)
        self.assertAlmostEqual(a, 2 * F * (0.818 + 0.320) - 10 * F * pmf, places=6)
        aq = real_quinol_affinity(row(), P, pmf)
        self.assertAlmostEqual(aq, 2 * F * (0.818 - 0.113) - 6 * F * pmf, places=6)

    def test_half_order_in_oxygen_and_first_order_in_redox_ratio(self):
        rt = R * T
        base = real_nadh_affinity(row(), P, 0.2)
        self.assertAlmostEqual(real_nadh_affinity(row(o2=4 * UNIT_O2_MOL), P, 0.2) - base, rt * math.log(2), places=6)
        self.assertAlmostEqual(real_nadh_affinity(row(nadh=0.2), P, 0.2) - base, rt * math.log(2), places=6)

    def test_gate_consistency_and_corruption(self):
        pmf = 0.2
        good = dict(row(), nad_drive=-math.expm1(-real_nadh_affinity(row(), P, pmf) / (R * T)),
                    fad_drive=-math.expm1(-(140000 - 6 * F * pmf) / (R * T)))
        check_respiratory_gates(good, P, pmf)
        with self.assertRaises(ValueError):
            check_respiratory_gates(dict(good, nad_drive=good['nad_drive'] * 1.01), P, pmf)
        # Fixed FAD gate is required even in the real-potential mode.
        with self.assertRaises(ValueError):
            check_respiratory_gates(dict(good, fad_drive=0.5), P, pmf)

    def test_t_audit_counts_flux_against_affinity(self):
        from validate_respiration import audit_t
        p = dict(P, matrix_volume_m3=VM)
        head = real_nadh_affinity(row(), P, 0.0) / (10 * F)
        r = dict(row(), nad_drive=0.0, vn=1e-20, Qox_rate=0.0)
        bad = audit_t([r], P, pmf_of=lambda _r: head + 0.01)
        self.assertEqual(bad['nadh'], 1)
        ok = audit_t([dict(r, vn=0.0)], P, pmf_of=lambda _r: head + 0.01)
        self.assertEqual(ok, {'nadh': 0, 'quinol': 0})
        qbad = audit_t([dict(r, vn=0.0, Qox_rate=1e-20)], P, pmf_of=lambda _r: 1.0)
        self.assertEqual(qbad['quinol'], 1)

    def test_initial_state_check_ignores_only_the_intervened_gate(self):
        from validate_respiration import check_initial_state_except_gate
        a = dict(row(), nad_drive=1.0, vn=0.0)
        check_initial_state_except_gate(dict(a, nad_drive=0.0), a)
        with self.assertRaises(ValueError):
            check_initial_state_except_gate(dict(a, NADH_m=1e-20), a)

    def test_static_head_and_depletion_close_the_gate(self):
        head = real_nadh_affinity(row(), P, 0.0) / (10 * F)
        self.assertEqual(quinol_gate(row(qh2=0.0), P, 0.1), 0.0)
        r = row()
        self.assertLess(abs(real_nadh_affinity(r, P, head)), 1e-6)
        self.assertIsNone(real_nadh_affinity(row(nadh=0.0), P, 0.1))
        self.assertIsNone(real_nadh_affinity(row(o2=0.0), P, 0.1))


class StudyRules(unittest.TestCase):
    def test_equivalence_direction_and_blocking(self):
        from validate_respiration import evaluate, status
        mk = lambda atp, pmf, bound=True: dict(rest_atp=dict(end=atp, max=atp),
                                               final_diagnostics=dict(pmf_v=pmf, own_gate_bound=bound))
        pairs = dict(gate220=mk(1.666, 0.2279), real_nadh=mk(1.667, 0.2289), real_nadh_q=mk(1.668, 0.2289))
        c = evaluate(pairs)
        self.assertTrue(c['B1_atp_equivalent'] and c['B2_higher_pmf_and_self_bound'] and c['B3_quinol_gate_equivalent'])
        self.assertEqual(status(c, True, True, True), 'supported')
        self.assertEqual(status(c, True, True, False), 'unverified')
        pairs['real_nadh'] = mk(1.70, 0.2270)
        c = evaluate(pairs)
        self.assertFalse(c['B1_atp_equivalent'])
        self.assertFalse(c['B2_higher_pmf_and_self_bound'])
        self.assertEqual(status(c, True, True, True), 'not_supported')
        self.assertEqual(status(c, True, None, True), 'unverified')


if __name__ == '__main__':
    unittest.main()
