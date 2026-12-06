import sys
from pathlib import Path
import unittest
import json
import numpy as np
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT/"experiments"/"EXP-mfpt-projection-closure"
sys.path.insert(0,str(EXP))
from endpoint_generalized_laurent import (
 build_generalized_laurent_representation,matrix_moment_from_laurent,
 memory_kernel_from_laurent,resolvent_from_laurent,run_generalized_laurent_audit)

class GeneralizedLaurentTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.audit=run_generalized_laurent_audit()
 def test_registered_generalized_laurent_audit(self):
  self.assertTrue(all(self.audit["assertions"].values()),self.audit["assertions"])
 def test_audit_payload_is_json_serializable(self):
  json.dumps(self.audit,allow_nan=False)
 def test_jordan_three_and_simple_pole(self):
  A=np.zeros((4,4),complex); A[:3,:3]=[[-1,1,0],[0,-1,1],[0,0,-1]]; A[3,3]=-4
  m=build_generalized_laurent_representation(A,[(-1,.4),(-4,.4)])
  j=next(x for x in m.poles if x.pole==-1); s=next(x for x in m.poles if x.pole==-4)
  self.assertEqual((j.algebraic_multiplicity,j.order),(3,3)); self.assertEqual(s.order,1)
  p1,p2,p3=j.coefficients
  self.assertLess(np.linalg.norm(p1@p1-p1,2),1e-12)
  self.assertLess(np.linalg.norm(p2-(A+np.eye(4))@p1,2),1e-12)
  self.assertLess(np.linalg.norm(p3-(A+np.eye(4))@p2,2),1e-12)
 def test_original_two_by_two_defective_control(self):
  A=np.array([[-1.,1.],[0.,-1.]],complex)
  m=build_generalized_laurent_representation(A,[(-1.,.4)],quadrature_order=1024)
  p=m.poles[0]
  self.assertEqual((p.algebraic_multiplicity,p.order),(2,2))
  self.assertLess(np.linalg.norm(p.coefficients[0]-np.eye(2),2),1e-12)
  N=np.array([[0.,1.],[0.,0.]],complex)
  self.assertLess(np.linalg.norm(p.coefficients[1]-N,2),1e-12)
  for s in (8.,-3.2,.4+.7j):
   self.assertLess(np.linalg.norm(np.linalg.solve(s*np.eye(2)-A,np.eye(2))-resolvent_from_laurent(m,s),2),1e-12)
 def test_semisimple_double_has_no_second_order_term(self):
  A=np.diag([-1.,-1.]).astype(complex); m=build_generalized_laurent_representation(A,[(-1,.4)])
  self.assertEqual((m.poles[0].algebraic_multiplicity,m.poles[0].order),(2,1))
  self.assertLess(np.linalg.norm((A+np.eye(2))@m.poles[0].coefficients[0],2),1e-12)
 def test_near_distinct_poles_are_not_merged(self):
  e=1e-4; A=np.array([[-1.,1.],[0.,-1.+e]],complex)
  m=build_generalized_laurent_representation(A,[(-1.,e/3),(-1.+e,e/3)],quadrature_order=1024)
  self.assertEqual(len(m.poles),2); self.assertEqual([x.order for x in m.poles],[1,1])
  exact=np.array([[1.,-1/e],[0.,0]],complex)
  self.assertLess(np.linalg.norm(m.poles[0].coefficients[0]-exact,2)/np.linalg.norm(exact,2),1e-9)
 def test_resolvent_kernel_and_six_moments(self):
  A=np.array([[-1.,1.,0.],[0.,-1.,1.],[0.,0.,-1.]],complex)
  B=np.array([[1.],[.5],[-.2]],complex); C=np.array([[.3,.7,1.]],complex)
  m=build_generalized_laurent_representation(A,[(-1,.4)],B=B,C=C)
  for k in range(6):
   self.assertLess(np.linalg.norm(C@np.linalg.matrix_power(A,k)@B-C@matrix_moment_from_laurent(m,k)@B,2),1e-11)
  for t in (0.,.4,1.5):
   self.assertLess(np.linalg.norm(C@expm(A*t)@B-memory_kernel_from_laurent(m,t),2),1e-11)
  for s in (8.,-3.2,.4+.7j):
   self.assertLess(np.linalg.norm(np.linalg.solve(s*np.eye(3)-A,np.eye(3))-resolvent_from_laurent(m,s),2),1e-11)

if __name__=="__main__": unittest.main()
