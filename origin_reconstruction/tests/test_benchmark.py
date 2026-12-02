import csv,json,unittest
from pathlib import Path
import numpy as np
import benchmark as b
ROOT=Path(__file__).resolve().parents[1]
class BenchmarkTests(unittest.TestCase):
 def test_scale_invariance(self):
  p=np.array([[3.,2,1],[-1,4,2],[5,-2,7]]);x=np.array([.3,.7,-.5]);np.testing.assert_allclose(b.unit(p-x),b.unit(1.05*p-1.05*x),atol=1e-14)
 def test_frequency_at_zero_epoch_and_velocity(self):
  p=np.array([[3.,2,1],[-1,4,2]]);f=np.array([100.,10.]);np.testing.assert_allclose(b.freq(f,np.array([0.,1e-13]),p,np.zeros(3),0.,np.zeros(3)),f)
 def test_retarded_epoch_sign(self):
  p=np.array([[1000.,0.,0.]]);f=np.array([10.]);pd=np.array([1e-13]);y=b.freq(f,pd,p,np.zeros(3),100.,np.zeros(3));self.assertGreater(y[0],f[0])
 def test_ledger(self):
  s=json.loads((ROOT/'results/summary.json').read_text());rr=list(csv.DictReader((ROOT/'results/trials.csv').read_text().splitlines()));self.assertEqual(len(rr),500)
  for k,q in s['cases'].items():
   a=[r for r in rr if r['case']==k];c=[r for r in a if r['accepted']=='1' and r['correct_identity']=='1'];self.assertEqual(len(a),q['n']);self.assertEqual(sum(r['accepted']=='1' for r in a),q['accepted']);self.assertEqual(len(c),q['correct_accepted'])
   for field in ('position_error_ly','age_error_year','velocity_error_kms','scale_error'):
    if c:self.assertAlmostEqual(float(np.median([float(r[field]) for r in c])),q[field+'_median'])
if __name__=='__main__':unittest.main()
