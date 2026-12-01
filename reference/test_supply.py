"""Unit tests for the registered v0.18 decision rules and Fick checks."""
import unittest
from validate_supply import check_supply, evaluate, primary_status, summarize


def pair(atp_end, atp_max, closed=False, na=(1.0, 0.9, 0.8), k=(1.0, 0.9, 0.8)):
    f10 = lambda d: 1 - abs(d[2]) / abs(d[0])
    return dict(rest_atp=dict(end=atp_end, max=atp_max),
                delta={'Na_i': dict(zip((0.35, 2.0, 10.0), na)), 'K_o': dict(zip((0.35, 2.0, 10.0), k))},
                f10={'Na_i': f10(na), 'K_o': f10(k)})


def rows(times, glc, o2, imports, rates):
    return [dict(time_s=t, glucose=g, O2=o, glc_import=i[0], O2_import=i[1],
                 glc_import_rate=r[0], O2_import_rate=r[1])
            for t, g, o, i, r in zip(times, glc, o2, imports, rates)]


class SupplyRules(unittest.TestCase):
    def test_supported_requires_every_registered_component(self):
        comp = evaluate({'closed': pair(0.1, 2.0, na=(1, .99, .98), k=(1, .99, .98)),
                         'supplied': pair(1.5, 2.0)})
        self.assertEqual(primary_status(comp, True), 'supported')

    def test_declining_atp_or_non_monotone_recovery_is_not_supported(self):
        comp = evaluate({'closed': pair(0.1, 2.0), 'supplied': pair(0.9, 2.0)})
        self.assertFalse(comp['P1_atp_sustained'])
        self.assertEqual(primary_status(comp, True), 'not_supported')
        comp = evaluate({'closed': pair(0.1, 2.0, na=(1, .99, .98)),
                         'supplied': pair(1.5, 2.0, na=(1.0, 0.8, 0.9))})
        self.assertFalse(comp['P2_monotone_Na_i'])

    def test_missing_closed_endpoint_is_indeterminate_not_success(self):
        closed = pair(None, 2.0)
        closed['f10'] = {'Na_i': None, 'K_o': None}
        comp = evaluate({'closed': closed, 'supplied': pair(1.5, 2.0)})
        self.assertIsNone(comp['P1_atp_above_closed'])
        self.assertEqual(primary_status(comp, True), 'indeterminate')
        self.assertEqual(primary_status(comp, False), 'unverified_convergence')

    def test_fick_rate_mismatch_is_detected(self):
        p = {'inside_volume_m3': 1e-15}
        s = dict(enabled=1, glc_boundary=1.0, o2_boundary=0.2, glc_conductance=2e-15, o2_conductance=8e-14)
        good = rows((0.0, 1e-3), (1e-15, 1e-15), (0.2e-15, 0.2e-15), ((0, 0), (0, 0)), ((0, 0), (0, 0)))
        check_supply('ok', good, p, s)
        bad = rows((0.0, 1e-3), (1e-15, 1e-15), (0.1e-15, 0.1e-15), ((0, 0), (0, 0)), ((0, 0), (0, 0)))
        with self.assertRaises(ValueError):
            check_supply('bad', bad, p, s)

    def test_import_must_integrate_its_rate(self):
        p = {'inside_volume_m3': 1e-15}
        s = dict(enabled=0, glc_boundary=0, o2_boundary=0, glc_conductance=0, o2_conductance=0)
        leak = rows((0.0, 1e-3), (1e-15, 1e-15), (0.2e-15, 0.2e-15), ((0, 0), (1e-18, 0)), ((0, 0), (0, 0)))
        with self.assertRaises(ValueError):
            check_supply('closed', leak, p, s)

    def test_halved_import_extent_on_a_smooth_ramp_is_detected(self):
        n, dt, rate = 1000, 1e-3, 1e-15
        times = [i * dt for i in range(n + 1)]
        exact = [rate * t for t in times]
        mk = lambda ext: [dict(time_s=t, glucose=1e-15, O2=0.2e-15, glc_import=0.0, O2_import=e,
                               glc_import_rate=0.0, O2_import_rate=rate) for t, e in zip(times, ext)]
        from validate_supply import check_import_integral
        check_import_integral('ok', mk(exact))
        with self.assertRaises(ValueError):
            check_import_integral('half', mk([0.5 * e for e in exact]))
        with self.assertRaises(ValueError):
            check_import_integral('stuck', mk([0.0 for _ in exact]))

    def test_conductances_are_recomputed_from_cited_constants(self):
        from validate_supply import expected_conductances
        g_glc, g_o2 = expected_conductances(1e-9)
        scale = (279.45 / 298.15) * (0.8900 / 1.463)
        self.assertAlmostEqual(g_o2 / (2.10e-9 * scale * 1e-9 / 15e-6), 1.0, places=12)
        self.assertAlmostEqual(g_glc / (0.2 * 6.73e-10 * scale / 2.56 * 1e-9 / 15e-6), 1.0, places=12)

    def test_summary_tau_uses_registered_endpoints(self):
        t = [0.0, 0.35, 2.0, 10.0]
        mk = lambda na: [dict(time_s=x, Na_i=v, K_o=v, ATP=1.0, ENa=0, EK=0, voltage_v=0, cycles=0,
                              O2_import=0, glc_import=0, O2=1, glucose=1, Cl_i=1, Cl_o=1)
                         for x, v in zip(t, na)]
        out = summarize(mk([0, 1.0, 0.9, 0.5]), mk([0, 0, 0, 0]), {})
        self.assertAlmostEqual(out['f10']['Na_i'], 0.5)
        self.assertGreater(out['tau_s']['Na_i'], 0)


if __name__ == '__main__':
    unittest.main()
