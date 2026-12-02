import unittest
import numpy as np
from atlas_model import *
class ModelTests(unittest.TestCase):
    def test_population(self):
        self.assertAlmostEqual(drake(2,1,1,.5,.5,.5,100),25)
        self.assertAlmostEqual(expected_detections(25,[.5,.5],[.1,.3]),5)
    def test_limits(self):
        self.assertEqual(p_upper_zero([0,0]),1)
        self.assertAlmostEqual(p_upper_zero(np.ones(1327)),1-.05**(1/1327),places=10)
        self.assertAlmostEqual(p_upper_zero(np.full(1327,.1)),(1-.05**(1/1327))/.1,places=10)
    def test_union(self):
        self.assertAlmostEqual(union_completeness_independent([.2,.3]),.44)
    def test_energy(self):
        for k in (1,2,3): self.assertAlmostEqual(kardashev_sagan(10.**(6+10*k)),k)
        self.assertAlmostEqual(eirp_w(1,1,1),4*np.pi*1e-26)
    def test_dispersion(self):
        self.assertAlmostEqual(dispersion_delay_s(26.8,400,420),.0646054448979592,places=5)
if __name__=='__main__': unittest.main()
