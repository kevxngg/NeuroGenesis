"""Independent rate/decision checks; synthetic values are not neuronal data."""
import math
import unittest
from synthase_controls import control_rates,direct_gate_bound
from validate_shuttle_enzymes import check_respiratory_gates
from validate_factorization import contrast, effective_mode
def fixture(mode):
    p=dict(matrix_volume=1e-16,temperature_k=279.45,h_per_atp=8/3,synthase_g0=-30500,
        synthase_href=1e-4,synthase_kd=.1,synthase_kp=.1,synthase_kt=.1,synthase_kh=1e-4,
        synthase_proton_half=1e-6,synthase_max=5e-15,synthase_kinetics=mode,atp_load=50000)
    row=dict(matrix_ATP=2e-16,matrix_ADP=.5e-16,matrix_Pi=3e-16,matrix_water=55000e-16,psi=.25)
    return p,row
class FactorizationChecks(unittest.TestCase):
    def test_balanced_control_obeys_real_affinity_and_direct_control_has_no_reverse(self):
        p,r=fixture(1)
        hi=hm=1e-4
        pmf=r['psi']
        f,b=control_rates(r,p,hi,hm,pmf)
        a=-30500+8.31446261815324*279.45*math.log(.5*3/(1000*2))+(8/3)*96485.33212331002*pmf
        self.assertAlmostEqual(math.log(f/b),a/(8.31446261815324*279.45),places=10)
        p['synthase_kinetics']=2
        f,b=control_rates(r,p,hi,hm,pmf)
        pref=5e-15*(.5/.6)*(3/3.1)*(1e-4/1.01e-4)**2
        self.assertAlmostEqual(f/(pref*-math.expm1(-a/(8.31446261815324*279.45))),1,places=12)
        self.assertEqual(b,0)
    def test_negative_real_affinity_stops_gate_but_reverses_balanced_control(self):
        p,r=fixture(1);r['psi']=0
        f,b=control_rates(r,p,1e-4,1e-4,0)
        self.assertLess(f-b,0)
        p['synthase_kinetics']=2
        self.assertEqual(control_rates(r,p,1e-4,1e-4,0),(0,0))
    def test_selector_cannot_silently_default_unknown_values(self):
        p,r=fixture(7)
        with self.assertRaises(ValueError):control_rates(r,p,1e-4,1e-4,.25)
    def test_switch_is_explicit_and_preserves_initial_mass_action(self):
        self.assertEqual(effective_mode(2,0.049),0)
        self.assertEqual(effective_mode(2,0.05),2)
        self.assertEqual(effective_mode(3,10),3)
    def test_contrasts_resolve_sign_and_keep_missing_refinements_indeterminate(self):
        a=dict(coarse=2e-15,fine=2e-15+1e-25,complete=True)
        b=dict(coarse=1e-15,fine=1e-15,complete=True)
        self.assertEqual(contrast(a,b,True)['status'],'supported')
        self.assertEqual(contrast(b,a,True)['status'],'not_supported')
        self.assertEqual(contrast(a,a,True)['status'],'indeterminate_resolution')
        self.assertEqual(contrast(a,dict(b,fine=None,complete=False),True)['status'],'indeterminate_incomplete')
        self.assertEqual(contrast(a,b,False)['status'],'unverified_convergence')
    def test_two_step_disagreement_defeats_a_small_signed_effect(self):
        a=dict(coarse=2e-15,fine=2.1e-15,complete=True)
        b=dict(coarse=2e-15,fine=2e-15,complete=True)
        r=contrast(a,b,True)
        self.assertEqual(r['status'],'indeterminate_resolution')
        self.assertGreater(r['resolution_mol'],r['difference_mol'])
    def test_failed_convergence_still_reports_available_estimates(self):
        a=dict(coarse=2e-15,fine=2.1e-15,complete=True)
        b=dict(coarse=1e-15,fine=1e-15,complete=True)
        r=contrast(a,b,False)
        self.assertIsNotNone(r['difference_mol']);self.assertIsNotNone(r['resolution_mol'])
        partial=contrast(dict(a,fine=None,complete=False),b,True)
        self.assertEqual(partial['coarse_difference_mol'],1e-15)
    def test_zero_capacity_is_not_a_singular_relaxation_problem(self):
        p,r=fixture(2);p['synthase_max']=0;r['matrix_ATP']=0
        self.assertEqual(direct_gate_bound(r,p,1e-4,1e-4,.25),0)
    def test_exported_respiratory_gate_is_not_an_unverified_diagnostic(self):
        p=dict(temperature_k=279.45,nad_energy=220000,fad_energy=140000)
        r=dict(nad_drive=0.0,fad_drive=0.0)
        check_respiratory_gates(r,p,.5)
        with self.assertRaises(ValueError):check_respiratory_gates(dict(r,nad_drive=-1234),p,.5)
if __name__=='__main__':unittest.main()
