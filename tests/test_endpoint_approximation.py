import sys
from pathlib import Path
import unittest
import json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT/"experiments"/"EXP-mfpt-projection-closure"
sys.path.insert(0,str(EXP))
from endpoint_approximation import ApproximationError,balanced_truncate,run_endpoint_approximation_audit,weak_residue_imaginary_axis_bound

class EndpointApproximationTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.audit=run_endpoint_approximation_audit()
 def test_registered_error_audit(self):
  self.assertTrue(all(self.audit["assertions"].values()),self.audit["assertions"])
 def test_audit_payload_is_json_serializable(self):
  json.dumps(self.audit,allow_nan=False)
 def test_weak_residue_bound_and_instability_guard(self):
  p=np.array([-.4,-1.5,-6.],complex); r=np.array([[[1.]],[[.05]],[[1e-4]]],complex)
  self.assertAlmostEqual(weak_residue_imaginary_axis_bound(p,r,[False,False,True]),1e-4/6,places=15)
  with self.assertRaises(ApproximationError):
   weak_residue_imaginary_axis_bound(np.array([1.]),np.array([[[1.]]]),np.array([True]))
 def test_balanced_truncation_reduces_whole_stable_pair(self):
  e=1e-3; A=np.diag([-1.,-1.-e]).astype(complex); B=np.ones((2,1),complex)
  C=np.array([[1/e,-1/e]],complex); D=np.zeros((1,1),complex)
  r=balanced_truncate(A,B,C,D,1)
  self.assertEqual(r.A.shape,(1,1)); self.assertLess(np.max(np.linalg.eigvals(r.A).real),0)
  self.assertLess(r.hankel_singular_values[1],r.hankel_singular_values[0])
  self.assertGreater(r.discarded_hsv_bound,0)

if __name__=="__main__": unittest.main()
