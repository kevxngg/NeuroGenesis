"""Known-signal and corruption tests for independent outer-membrane checks."""
import unittest
import json
from pathlib import Path
from validate_shuttle_enzymes import check_outer_ledgers
from validate_outer_membrane import passive_rate, evaluate, check_initial_state, check_frozen_fixture, check_transport, check_boundary_integral, classify


def fixture():
    a = dict(protons=1e-15, buffer_H=2e-15, ims_H=1e-15, ims_bound=2e-15,
             matrix_H=1e-15, matrix_bound=2e-15, K_i=4e-13, K_o=2e-14,
             ims_K=4e-14, outer_H=0.0, transferred_H=0.0, transfer_charge=0.0,
             G=0.0, T=0.0, NR=0.0, FR=0.0, Qox=0.0, synth_ATP=0.0,
             leak_extent=0.0, AGC_e=0.0, PiC=0.0, ANT=0.0, cycles=0.0,
             L=0.0, MDH1_e=0.0, MDH2_e=0.0, GPD1_e=0.0)
    b = dict(a, outer_H=1e-17, transferred_H=1e-17,
             protons=a['protons']-1e-17, ims_H=a['ims_H']+1e-17,
             K_i=a['K_i']+1e-17, ims_K=a['ims_K']-1e-17)
    return a, b


class OuterMembraneChecks(unittest.TestCase):
    def test_exact_signed_transfer_and_reverse_keep_ledgers(self):
        a,b=fixture()
        check_outer_ledgers(a,b,8/3)
        # Reverse trajectory starts from the original state, with opposite e.
        for key in ('outer_H','transferred_H','protons','ims_H','K_i','ims_K'):
            b[key]=2*a[key]-b[key]
        check_outer_ledgers(a,b,8/3)

    def test_missing_counterion_and_each_wrong_proton_reserve_are_detected(self):
        for key in ('protons','ims_H','matrix_H','K_i','ims_K','transfer_charge'):
            a,b=fixture()
            b[key]+=1e-17
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_outer_ledgers(a,b,8/3)

    def test_independent_zero_current_and_equilibrium(self):
        j,phi=passive_rate(2e-4,1e-4,400,400,1e-12,2e-12)
        self.assertGreater(j,0)
        self.assertAlmostEqual((j+2e-12*400*phi)/j,0,places=12)
        self.assertEqual(passive_rate(2e-4,1e-4,400,200,1e-12,2e-12)[0],0)
        self.assertEqual(passive_rate(2e-4,1e-4,400,400,0,2e-12)[0],0)

    def test_primary_requires_sustained_atp_and_both_ionic_recoveries(self):
        def p(end):
            return dict(rest_atp=dict(end=end,max=2.0),delta={k:{.35:1e-17,10.0:8e-18} for k in ('Na_i','K_o')})
        self.assertTrue(all(evaluate({'open':p(1.2),'blocked':p(.4)}).values()))
        self.assertFalse(evaluate({'open':p(.9),'blocked':p(.4)})['P1_atp_sustained'])
        q=p(1.2);q['delta']['K_o'][10.0]=1.1e-17
        self.assertFalse(evaluate({'open':q,'blocked':p(.4)})['P2_recovery_K_o'])
        self.assertIsNone(evaluate({'open':p(None),'blocked':p(.4)})['P1_atp_sustained'])

    def test_insufficient_observed_load_is_failure_but_missing_endpoint_is_unknown(self):
        def p(d):
            return dict(rest_atp=dict(end=1.2,max=2),delta={k:dict(d) for k in ('Na_i','K_o')})
        closed=p({.35:1e-17,10.0:8e-18})
        small=p({.35:1e-24,10.0:0.0})
        self.assertFalse(evaluate({'open':small,'blocked':closed})['P2_recovery_Na_i'])
        absent=p({.35:1e-17,10.0:None})
        self.assertIsNone(evaluate({'open':absent,'blocked':closed})['P2_recovery_Na_i'])
        small_missing=p({.35:1e-24,10.0:None})
        self.assertFalse(evaluate({'open':small_missing,'blocked':closed})['P2_recovery_Na_i'])

    def test_equal_initial_states_allow_boundary_rates_but_reject_changed_atp(self):
        a=dict(ATP=8e-16,O2=2e-16,outer_H=0.0,outer_H_rate=0.0,outer_phi=0.0,O2_import_rate=0.0,glc_import_rate=0.0)
        b=dict(a,O2_import_rate=-1.6e-14,outer_H_rate=1e-30,outer_phi=1e-16)
        check_initial_state(a,b)
        with self.assertRaises(ValueError):
            check_initial_state(a,dict(b,ATP=9e-16))

    def test_frozen_fixture_rejects_shared_parameter_drift(self):
        f=json.loads(Path(__file__).with_name('outer_membrane_v018_fixture.json').read_text())
        p=f['parameters'];v=p['inside_volume_m3']
        first=dict(f['initial_state'])
        first.update({k:c*v for k,c in (('ATP',.8),('ADP',1.22),('Pi',4.22),('Na_i',50),('K_i',400),('glucose',1),('O2',.2),('protons',1e-4))})
        first.update(lactate=0,INa=-.03,IK=.02,ICl=0,Ipump=.01)
        check_frozen_fixture(p,f['pump'],first)
        with self.assertRaises(ValueError):
            check_frozen_fixture(dict(p,temperature_k=310.0),f['pump'],first)
        with self.assertRaises(ValueError):
            check_frozen_fixture(p,f['pump'],dict(first,NAD_c=2*first['NAD_c']))

    def test_observed_potential_must_cancel_observed_current(self):
        p=dict(inside_volume_m3=1,ims_volume=1)
        c=dict(gH=1e-12,gK=2e-12,initial_K=400)
        r=dict(time_s=0,protons=1e-4,ims_H=1e-4,K_i=400,ims_K=400,
               outer_H=0,outer_H_rate=0,outer_phi=0,K_out=0,cycles=0)
        check_transport('known',[r],p,c)
        with self.assertRaises(ValueError):
            check_transport('corrupt',[dict(r,outer_phi=5e-13)],p,c)

    def test_incomplete_refinement_cannot_support_primary_but_retains_observed_failure(self):
        self.assertEqual(classify({'p':True},True,False),'indeterminate')
        self.assertEqual(classify({'p':False},True,False),'not_supported')
        self.assertEqual(classify({'p':True},False,False),'unverified_convergence')

    def test_quadrature_covers_curved_prefix_but_rejects_halved_constant_extent(self):
        # Known j=k*t², integral k*t³/3; one underresolved bin, no model outcome.
        dt,k=.001,1e-12
        rows=[dict(time_s=t,glc_import=0,glc_import_rate=0,O2_import=k*t**3/3,O2_import_rate=k*t*t) for t in (0,dt)]
        check_boundary_integral('quadratic',rows)
        rows=[dict(time_s=i*dt,glc_import=0,glc_import_rate=0,O2_import=.5e-15*i*dt,O2_import_rate=1e-15) for i in range(10)]
        with self.assertRaises(ValueError):
            check_boundary_integral('halved',rows)

if __name__=='__main__':
    unittest.main()
