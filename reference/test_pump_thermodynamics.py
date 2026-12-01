import math
import unittest
from validate_basal_pump import pump_state, check_pump, check_reference, primary_status


class PumpThermodynamicTests(unittest.TestCase):
    def fixture(self):
        p=dict(inside_volume_m3=1e-15,outside_volume_m3=1e-15,temperature_k=279.45,
               gNa=0.,gK=0.,gCl=0.)
        c=dict(enabled=1.,capacity=1e-6,g0=-30500.,h_ref=1e-4,
               na_scale=10.,k_scale=2.,atp_scale=.001,gNa_background=0.,gK_background=0.)
        r=dict(Na_i=50e-15,Na_o=398.7508787726521e-15,K_i=400e-15,
               K_o=16.345313403697915e-15,ATP=.02e-15,ADP=2e-15,Pi=5e-15,
               water=55000e-15,protons=1e-19,ENa=.05,EK=-.077,ECl=-.065,
               voltage_v=-.065,m=0.,h=0.,n=0.,Ipump=0.,INa=0.,IK=0.,ICl=0.)
        return r,p,c

    def test_one_molar_standard_and_phosphate_proton_dependence(self):
        r,p,c=self.fixture()
        net,a,f,b=pump_state(r,p,c)
        expected=30500-8.31446261815324*279.45*math.log(.5)-96485.33212331002*.369
        self.assertAlmostEqual(a,expected,places=8)
        self.assertLess(net,0)
        self.assertAlmostEqual(math.log(f/b),a/(8.31446261815324*279.45),places=10)
        r['Pi']*=2
        _,changed,_,_=pump_state(r,p,c)
        self.assertAlmostEqual(a-changed,8.31446261815324*279.45*math.log(2),places=8)

    def test_zero_directional_substrates_are_not_hidden_energy(self):
        r,p,c=self.fixture()
        r['ATP']=0
        self.assertLess(pump_state(r,p,c)[0],0)
        r['ADP']=0
        self.assertEqual(pump_state(r,p,c)[0],0)
        check_pump(r,p,c)
        r['Ipump']=.001
        with self.assertRaises(ValueError): check_pump(r,p,c)

    def test_sodium_background_current_is_explicit(self):
        r,p,c=self.fixture()
        r['ATP']=r['ADP']=0
        c['gNa_background']=1
        with self.assertRaises(ValueError): check_pump(r,p,c)
        r['INa']=-.115
        check_pump(r,p,c)

    def test_frozen_reference_rejects_changed_energy_and_unbalanced_leak(self):
        r,p,c=self.fixture()
        p.update(area_m2=1e-9,gNa=1200.,gK=360.,gCl=3.)
        r.update(ATP=.8e-15,ADP=1.22e-15,Pi=4.22e-15,ECl=-.0543,
                 Cl_i=40e-15,glucose=1e-15,O2=.2e-15)
        check_reference('healthy_unbalanced_rest',r,p,c)
        with self.assertRaises(ValueError):
            check_reference('healthy_unbalanced_rest',dict(r,ATP=.7e-15),p,c)
        with self.assertRaises(ValueError):
            check_reference('healthy_unbalanced_rest',r,p,dict(c,gNa_background=.1))

    def test_primary_distinguishes_unresolved_and_failed_convergence(self):
        self.assertEqual(primary_status({'x':True},True),'supported')
        self.assertEqual(primary_status({'x':None},True),'indeterminate')
        self.assertEqual(primary_status({'x':False,'y':None},True),'not_supported')
        self.assertEqual(primary_status({'x':True},False),'unverified_convergence')


if __name__=='__main__': unittest.main()
