"""Tests of the new force candidate, independent of archived trajectories."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

DIRECTORY = Path(__file__).resolve().parents[1] / "experiments/EXP-fw-response-zero/force_candidate"
spec = importlib.util.spec_from_file_location("r113_force_candidate", DIRECTORY / "generator.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)


class CandidateTests(unittest.TestCase):
    def test_geometry_and_constant_port_norm(self):
        p = g.DEFAULT
        for r, target in ((.8, .225), (1., 0.), (1.25, -.225)):
            h, _, _ = g.operator(p.j/p.kappa*target, .1, r)
            bright, dark = g.frame(r)
            self.assertAlmostEqual(bright @ h @ dark, 0.)
            np.testing.assert_allclose(h @ dark, (dark @ h @ dark)*dark, atol=1.e-15)
            self.assertAlmostEqual(np.linalg.norm(h[:2, 2]), 1.1*p.g)
            h2 = g.operator(p.j/p.kappa*target + .01, .1, r)[0]
            self.assertGreater(abs(bright @ h2 @ dark), .0001)

    def test_stationarity_and_dark_preparation(self):
        p = g.DEFAULT
        for qp in (0., .2):
            h = g.operator(qp, .1, 1.)[0]
            e, v = np.linalg.eigh(h)
            w = v[2]**2
            f, _ = g.population(e, p)
            a = 1/(1+np.exp((e-p.mu_l)/(g.KB*p.temperature)))
            b = 1/(1+np.exp((e-p.mu_r)/(g.KB*p.temperature)))
            gain = w*(p.gamma_l*a + p.gamma_r*b)
            loss = w*(p.gamma_l*(1-a) + p.gamma_r*(1-b))
            np.testing.assert_allclose(gain*(1-f) - loss*f, 0., atol=2e-17)
            self.assertTrue(np.all((0 < f) & (f < 1)))
            if qp == 0:
                self.assertLess(min(w), 1e-24)
                self.assertAlmostEqual(g.electronic(qp, .1, 1.)["ND"], f[np.argmin(w)])

    def test_electronic_force_from_energy_primitive(self):
        p = g.DEFAULT
        def primitive(qp, qh):
            e = np.linalg.eigvalsh(g.operator(qp, qh, 1.25)[0])
            kt = g.KB * p.temperature
            # Derivative of -kT log(1+exp((mu-E)/kT)) is f(E).
            return -kt*np.sum((p.gamma_l*np.logaddexp(0, (p.mu_l-e)/kt)
                               + p.gamma_r*np.logaddexp(0, (p.mu_r-e)/kt))/(p.gamma_l+p.gamma_r))
        x, h, step = .27, -.12, 1.e-5
        f = g.electronic(x, h, 1.25)
        self.assertAlmostEqual(f["Fp"], -(primitive(x+step,h)-primitive(x-step,h))/(2*step), places=10)
        self.assertAlmostEqual(f["Fh"], -(primitive(x,h+step)-primitive(x,h-step))/(2*step), places=10)

    def test_residual_and_force_tangent(self):
        x, h, u = np.array([0., .13, .6]), np.array([-.1, .1, .2]), .013
        for r in (.8, 1., 1.25):
            terms = [g.electronic(x, h, r, arms=a)["ND"] for a in ((1,1),(1,0),(0,1),(0,0))]
            np.testing.assert_allclose(g.frozen_residual(x,h,r), terms[0]-terms[1]-terms[2]+terms[3], atol=2e-15)
            step = 1e-4
            approx = (np.array(g.forces_joint(x,h,r=r,u=u+step,memory=.27))
                      - np.array(g.forces_joint(x,h,r=r,u=u-step,memory=.27))) / (2*step)
            exact = g.force_tangent(x,h,r=r,u=u,memory=.27)
            np.testing.assert_allclose(exact, approx, atol=3e-11, rtol=3e-8)
            self.assertGreater(np.max(abs(approx)), .0001)

    def test_grid_and_endpoint_interface(self):
        x, h = [-.25, 0, .4], [-.1, .2]
        a = g.grid_arrays(x, h, .8, u=1.)
        fp, fh = g.forces_joint(np.array(x)[:,None], h, "det_on", r=.8)
        np.testing.assert_allclose(fp, a["Fp"]-g.DEFAULT.spring*np.array(x)[:,None])
        np.testing.assert_allclose(fh, a["Fh"]-g.DEFAULT.spring*np.array(h))
        np.testing.assert_allclose(g.forces_joint(0,.2,"det_off"),g.forces_joint(0,.2,u=0.))
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)/"grid.npz"
            np.savez(src, **a)
            errors = g.compare_grid(src,.8,1.)
            self.assertEqual(max(v["max_abs"] for v in errors.values()), 0.)
            a["Fp"] = a["Fp"]+.01
            np.savez(src, **a)
            self.assertAlmostEqual(g.compare_grid(src,.8,1.)["Fp"]["max_abs"], .01)

    def test_archived_lookup_interpolates_interior_and_holds_boundary(self):
        lookup_spec = importlib.util.spec_from_file_location("fw_archive_table", DIRECTORY/"archived_lookup.py")
        look = importlib.util.module_from_spec(lookup_spec)
        lookup_spec.loader.exec_module(look)
        axes = np.arange(7.)
        x, y = np.meshgrid(axes,axes,indexing="ij")
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)/"fields.npz"
            np.savez(src, QP=axes, QH=axes, Fp=x**2+.5*y, Fh=y**2-x)
            grid = look.ArchivedLookup(src)
        qp, qh = np.array([2.4, 0., 8.]), np.array([3.1, 0., 8.])
        xx, yy = np.clip(qp,1,5), np.clip(qh,1,5)
        got = grid.electronic(qp,qh)
        np.testing.assert_allclose(got[:,0], xx**2+.5*yy)
        np.testing.assert_allclose(got[:,1], yy**2-xx)
        fp, fh = grid.detuning_force(2.4,3.1,.7,mean=.5,gain=.8)
        self.assertAlmostEqual(fp,(2.4-.16)**2+.5*3.1-.2*2.4)
        self.assertAlmostEqual(fh,3.1**2-(2.4-.16)-.2*3.1)

    def test_invalid_inputs(self):
        for r in (0, -1, np.inf):
            with self.assertRaises(ValueError):
                g.forces_joint(0, 0, r=r)
        for kwargs in (dict(mode="wrong"), dict(mode="det_on",u=0), dict(u=np.nan), dict(memory=1.1)):
            with self.assertRaises(ValueError):
                g.forces_joint(0,0,**kwargs)
        with self.assertRaises(ValueError):
            g.grid_arrays([0, 0], [0, 1], 1.)
