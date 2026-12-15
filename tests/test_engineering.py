import unittest
from solver import solve
from engineering import evaluate, board, optimize
class EngineeringTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r=solve({},False)
    def test_terminal_balance(self): self.assertAlmostEqual(self.r['metrics']['terminal_real_W'],self.r['metrics']['modeled_W'],10)
    def test_dc_voltage(self):
        r=solve({'frequency':0},False); self.assertAlmostEqual(r['metrics']['max_coil_voltage_peak_V'],2); self.assertEqual(r['metrics']['total_reactive_var'],0)
    def test_zero_current(self): self.assertEqual(evaluate(solve({'current':0},False))['dc_W'],0)
    def test_losses(self):
        e=evaluate(self.r,{'driver_efficiency':.8,'core_loss_W':1,'auxiliary_W':2}); self.assertAlmostEqual(e['dc_W'],(self.r['metrics']['modeled_W']+1)/.8+2)
    def test_thermal(self):
        e=evaluate(self.r); self.assertEqual(e['thermal_curve'][0]['temp_C'],25); self.assertLess(e['end_C'],e['steady_C']); self.assertGreater(e['end_C'],25)
    def test_screen(self): self.assertTrue(any('voltage' in f.lower() for f in evaluate(self.r,{'bus_V':1})['flags']))
    def test_board(self):
        b=board({},self.r); self.assertAlmostEqual(b['required_N'],889.644323,5); self.assertAlmostEqual(b['module_projection']['lift_N'],4*self.r['metrics']['lift_N']); self.assertAlmostEqual(b['budget']['nominal_Wh'],625)
    def test_feedback(self): self.assertIsNone(board({'target_lift_per_W':.0001})['self_consistent_mass_kg'])
    def test_fan_area(self): self.assertAlmostEqual(board({'area_m2':1})['air']['power_W']/board()['air']['power_W'],.5)
    def test_zero_leak(self): self.assertEqual(board({'leakage_mm':0})['cushion']['power_W'],0)
    def test_invalid(self):
        for f in (lambda:evaluate(self.r,{'driver_efficiency':0}),lambda:board({'modules':1.5}),lambda:optimize({},count=1)):
            with self.assertRaises(ValueError): f()
    def test_optimizer(self):
        a=optimize({},count=6,refine=True); self.assertEqual(len(a['rows']),6); self.assertEqual(len(a['refined']),4); self.assertEqual(a['baseline']['settings']['shape'],'flat'); self.assertTrue(all(r['settings']['mesh']==1 for r in a['refined'])); self.assertTrue(all(r.get('metrics') for r in a['refined']))
if __name__=='__main__': unittest.main()
