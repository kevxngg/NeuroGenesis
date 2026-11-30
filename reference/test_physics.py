import unittest
from physics import *
class PhysicsTests(unittest.TestCase):
    def test_attraction(self):
        p=Body('proton',(0,0,0)); e=Body('electron',(1e-9,0,0)); f,u=pair(p,e)
        self.assertGreater(f[0],0); self.assertLess(u,0); self.assertEqual(pair(e,p)[0][0],-f[0])
    def test_repulsion(self):
        for kind in ('proton','electron'):
            self.assertLess(pair(Body(kind,(0,0,0)),Body(kind,(1e-9,0,0)))[0][0],0)
    def test_neutron(self): self.assertEqual(pair(Body('neutron',(0,0,0)),Body('electron',(1e-9,0,0))),((0.,0.,0.),0.))
    def test_dynamics(self):
        w=World([Body('proton',(0,0,0)),Body('proton',(1e-9,0,0))]); e=w.energy()
        for _ in range(1000): w.step(1e-17)
        self.assertLess(w.bodies[0].x[0],0); self.assertLess(abs(w.energy()/e-1),1e-6); self.assertLess(abs(w.momentum()[0]),1e-35)
    def test_free_neutron(self):
        w=World([Body('neutron',(0,0,0),(100,0,0))]); w.step(1e-9); self.assertAlmostEqual(w.bodies[0].x[0],1e-7)
    def test_failure(self):
        w=World([Body('proton',(0,0,0))]); before=w.bodies
        with self.assertRaises(ValueError): w.step(-1)
        self.assertEqual(w.time,0); self.assertEqual(w.bodies,before)
        with self.assertRaises(ValueError): pair(Body('proton',(0,0,0)),Body('electron',(0,0,0)))
    def test_energies(self):
        self.assertAlmostEqual(energy_ev(1),-13.5983,places=3); self.assertAlmostEqual(energy_ev(2)-energy_ev(1),10.1987,places=3)
    def test_stationary(self): self.assertEqual(density(A,0),density(A,1e-15))
    def test_normalization(self):
        dr=A/500
        for t in (0.,1e-16,2e-16): self.assertAlmostEqual(sum(radial((i+.5)*dr,t,.6,.8)*dr for i in range(20000)),1,places=6)
    def test_time_evolution(self): self.assertNotEqual(density(A,0,.6,.8),density(A,1e-16,.6,.8))
    def test_invalid(self):
        with self.assertRaises(ValueError): density(A,0,1,1)
        with self.assertRaises(ValueError): energy_ev(0)
if __name__=='__main__': unittest.main()
