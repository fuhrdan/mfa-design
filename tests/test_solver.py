import unittest
from solver import solve,validate
class PhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.base=solve({},False)['metrics']
    def m(self,**kw): return solve(kw,False)['metrics']
    def test_default_lift(self): self.assertGreater(self.base['lift_N'],0)
    def test_dc(self): self.assertAlmostEqual(self.m(frequency=0)['lift_N'],0,12)
    def test_insulator(self):
        m=self.m(material='acrylic'); self.assertEqual(m['plate_W'],0); self.assertEqual(m['lift_N'],0)
    def test_zero_current(self): self.assertEqual(self.m(current=0)['lift_N'],0)
    def test_current_squared(self): self.assertAlmostEqual(self.m(current=2)['lift_N']/self.base['lift_N'],4,8)
    def test_reverse(self):
        m=self.m(direction=-1); self.assertAlmostEqual(m['lift_N'],self.base['lift_N'],10); self.assertAlmostEqual(m['thrust_N'],-self.base['thrust_N'],10)
    def test_single_coil_symmetry(self): self.assertAlmostEqual(self.m(coils=1)['thrust_N'],0,10)
    def test_in_phase_symmetry(self): self.assertAlmostEqual(self.m(phase=0)['thrust_N'],0,10)
    def test_energy(self): self.assertLess(abs(self.base['energy_error_W']),1e-9)
    def test_residual(self): self.assertLess(self.base['residual'],1e-9)
    def test_isolated_plate(self): self.assertLess(self.base['net_plate_current_A'],1e-9)
    def test_mesh(self): self.assertLess(abs(self.m(mesh=1)['lift_N']/self.base['lift_N']-1),.2)
    def test_gap(self): self.assertLess(self.m(gap=20)['lift_N'],self.base['lift_N'])
    def test_geometry(self):
        for shape in ['flat','convex','concave','asymmetric','custom']: self.assertGreater(self.m(shape=shape)['lift_N'],0)
    def test_invalid(self):
        for s in [{'frequency':-1},{'width':40},{'mesh':0},{'coils':2.5},{'direction':0},{'shape':'custom','custom_profile':[1,2]}]:
            with self.assertRaises(ValueError): validate(s)
    def test_field_shape(self):
        f=solve({'coils':2})['field']; self.assertEqual(len(f['B_mT']),f['nx']*f['nz'])
if __name__=='__main__': unittest.main()
