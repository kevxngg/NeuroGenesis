"""Hand-derived diagnostics and corruption checks, independent of Rust."""
import unittest
from validate_activity import (recovery, paired_changes, check_ledgers,
                               check_protocol, check_pair, check_summary, convergence_metrics,
                               check_electrode)


class ActivityTests(unittest.TestCase):
    def test_linear_recovery_retains_worsening_and_crossing(self):
        self.assertEqual(recovery(4.0, -1.0), (0.75, True))
        self.assertEqual(recovery(-4.0, -6.0), (-0.5, False))
        self.assertEqual(recovery(0.0, 1.0), (None, False))

    def test_matching_rest_cancels_basal_drift(self):
        rest = [{'time_s': 0.35, 'Na_i': 10.0}, {'time_s': 2.0, 'Na_i': 20.0}]
        train = [{'time_s': 0.35, 'Na_i': 14.0}, {'time_s': 2.0, 'Na_i': 21.0}]
        self.assertEqual(paired_changes(train, rest, 'Na_i'), (4.0, 1.0))

    def test_missing_or_misaligned_samples_are_rejected(self):
        with self.assertRaises(ValueError):
            paired_changes([{'time_s': 0.35, 'Na_i': 1.0}], [], 'Na_i')

    def test_hidden_atp_or_ion_recovery_is_rejected(self):
        first = dict(ATP=2e-17, ADP=2e-15, Pi=5e-15, cycles=0.0,
                     G=0.0, ANT=0.0, Na_i=50e-15, K_o=20e-15,
                     Na_out=0.0, K_out=0.0)
        row = dict(first, ATP=1.7e-17, ADP=2.003e-15, Pi=5.003e-15,
                   cycles=3e-18, Na_i=50e-15-9e-18, K_o=20e-15-6e-18)
        check_ledgers(first, row)
        for key in ('ATP', 'Na_i', 'K_o'):
            corrupted = dict(row)
            corrupted[key] += 1e-17
            with self.assertRaises(ValueError):
                check_ledgers(first, corrupted)

    def test_half_step_cannot_reuse_coarse_run_or_skip_time_samples(self):
        p = dict(dt_s=2.5e-6, steps=800000, sample_every=200)
        rows = [dict(time_s=i*.0005) for i in range(4001)]
        check_protocol('reference_train', p, rows)
        with self.assertRaises(ValueError):
            check_protocol('reference_train_half', p, rows)
        rows[20]['time_s'] += .0001
        with self.assertRaises(ValueError):
            check_protocol('reference_train', p, rows)

    def test_paired_intervention_cannot_change_initial_pool_or_kinetics(self):
        rows = [dict(ATP=1e-17)]
        check_pair(rows, rows, {'pump_max': 1e-6}, {'pump_max': 1e-6})
        with self.assertRaises(ValueError):
            check_pair(rows, [dict(ATP=2e-17)], {}, {})
        with self.assertRaises(ValueError):
            check_pair(rows, rows, {'pump_max': 1e-6}, {'pump_max': 0})

    def test_full_step_diagnostics_allow_prestimulus_spikes_and_reject_wrong_work(self):
        record = dict(spikes='7', train_spikes='5', recovery_spikes='1',
                      min_atp_mol='1e-17', max_pump_work_j_mol='36000')
        rows = [dict(ENa=.05, EK=-.077, voltage_v=-.065, ATP=2e-17)]
        self.assertEqual(check_summary(record, rows), 1)
        for key, value in [('max_pump_work_j_mol','23060'), ('min_atp_mol','3e-17'),
                           ('max_pump_work_j_mol','nan')]:
            with self.assertRaises(ValueError):
                check_summary(dict(record, **{key: value}), rows)

    def test_convergence_includes_primary_membrane_ion_pools(self):
        a = [dict(time_s=0.0, voltage_v=-.065, Na_i=5e-14, K_o=2e-14)]
        b = [dict(time_s=0.0, voltage_v=-.065, Na_i=5.01e-14, K_o=2e-14)]
        result = convergence_metrics(a, b, ('Na_i','K_o'))
        self.assertFalse(result['passed'])
        self.assertGreater(result['max_relative_pool'], .001)

    def test_tiny_signed_deviations_do_not_lose_baseline_crossing(self):
        self.assertEqual(recovery(1e-300, -1e-300, 0), (0.0, True))

    def test_electrode_uses_integer_protocol_not_accumulated_clock_roundoff(self):
        p = dict(dt_s=1.25e-6, sample_every=400, area_m2=1e-9)
        # At sample 500, the fourth pulse has not yet run; three pulses = 0.6 pC.
        row = dict(time_s=.2500000000006, injected_charge_c=6e-13)
        check_electrode(row, 500, p, .2)
        with self.assertRaises(ValueError):
            check_electrode(dict(row, injected_charge_c=8e-13), 500, p, .2)


if __name__ == '__main__':
    unittest.main()
