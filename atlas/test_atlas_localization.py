import unittest
import numpy as np
from atlas_localization import C, geometric_delays, solve_direction, estimate_delay, angular_error_deg
from benchmark_localization import R
class LocalizationTests(unittest.TestCase):
    def test_exact_direction(self):
        s=np.array([.8,.0,.6]); f=solve_direction(R,geometric_delays(R,s)); self.assertLess(angular_error_deg(s,f['direction']),1e-8)
    def test_sign(self):
        r=np.array([[0,0,0],[C,0,0]]); self.assertAlmostEqual(geometric_delays(r,[1,0,0])[0],-1.)
    def test_correlation(self):
        x=np.zeros(512); x[100:120]=np.random.default_rng(42).normal(size=20); y=np.roll(x,7); d,p=estimate_delay(x,y,1000,.02); self.assertAlmostEqual(d,.007,places=5); self.assertGreater(p,.99)
    def test_rank_deficiency(self):
        with self.assertRaises(ValueError): solve_direction(np.array([[0,0,0],[1,0,0],[0,1,0],[1,1,0]]),[0,0,0])
    def test_zero_variance(self):
        with self.assertRaises(ValueError): estimate_delay(np.ones(100),np.ones(100),1,1)
    def test_angular_error(self): self.assertAlmostEqual(angular_error_deg([1,0,0],[0,1,0]),90)
