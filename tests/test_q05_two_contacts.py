"""Independent spectral evolution and integer small-time check of the Q05 register."""
import json
from fractions import Fraction
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import eigvalsh


def packet(name):
    return json.loads((Path('closure/inputs') / (name+'.json')).read_bytes())


class RegisterSwitch(unittest.TestCase):
    def check_interval(self, value, span):
        low, high = map(float, span)
        # Independent floating-point diagonalization; the published rational intervals stand alone.
        self.assertLessEqual(low-3e-14, value)
        self.assertLessEqual(value, high+3e-14)
        self.assertLess(high-low, 2e-12)

    def model_basis(self):
        graph = packet('q05_chiral_sector')
        modes = packet('q05_sector_transport')['vectors_on_B']
        x, y = np.asarray(graph['sites']).T
        n = len(x)
        h = ((x[:,None]-x)**2+3*(y[:,None]-y)**2 == 4).astype(int)
        sites = list(map(tuple, graph['sites']))
        a, b, a2, b2 = map(sites.index, [(-1,-1),(-2,0),(-1,1),(-2,2)])
        int_h1 = 2*h
        int_h1[a,b] = int_h1[b,a] = 3
        target_energy, basis = np.linalg.eigh(int_h1/2)
        w = basis[:,abs(target_energy)<1e-12]
        raw_v = np.zeros((n,2),dtype=int)
        raw_v[graph['n_A']:] = np.array([modes['common'], modes['old_bright']]).T
        raw_w = raw_v.copy()
        raw_w[graph['n_A']:,1] = modes['new_bright']
        v = raw_v / np.linalg.norm(raw_v,axis=0)
        np.testing.assert_allclose(h@v,0,atol=1e-14)
        self.assertEqual(w.shape, (22,2))
        return n, h, int_h1, (a,b), (a2,b2), raw_v, raw_w, v, w

    def test_switch_and_target(self):
        published = packet('q05_two_contact_switch')
        n, h, int_h1, (a,b), (a2,b2), raw_v, raw_w, v, w = self.model_basis()
        c = np.zeros_like(h)
        for key, edge, fourth in [('one_contact',(a,b),[[0,0],[0,21120]]),
                                  ('two_contacts',(a2,b2),[[128,-64],[-11008,22400]])]:
            with self.subTest(arm=key):
                i,j=edge
                c[i,j]=c[j,i]=1
                k2=np.block([[2*h,2*c],[2*c,int_h1]])
                power=np.vstack([raw_v, np.zeros_like(raw_v)])
                for order in range(1,5):
                    power=k2@power
                    np.testing.assert_array_equal(raw_w.T@power[n:], fourth if order==4 else np.zeros((2,2)))
                eigen, evec=np.linalg.eigh(k2/2)
                switched=(evec[n:]*np.exp(-1j*eigen))@(evec[:n].T@v)
                singular=np.linalg.svd(switched,compute_uv=False)[::-1]
                target=w.T@switched
                outside=switched-w@target
                s=switched.conj().T@switched
                g=target.conj().T@target
                row=published[key]
                for value, span in zip(singular,row['singular_value_intervals']):
                    self.check_interval(value,span)
                for name, mat in [('switch',s),('switch_and_target',g),
                                  ('switch_outside_target',outside.conj().T@outside)]:
                    expected=row['normalized_effects_00_01_11'][name]
                    np.testing.assert_allclose(mat[np.triu_indices(2)],expected,rtol=0,atol=2e-15)
                    for z,span in zip(np.linalg.eigvalsh(mat),row['min_max_probability_intervals'][name]):
                        self.check_interval(z,span)
                    for z,span in zip(mat.diagonal().real,row['g_and_x_probability_intervals'][name]):
                        self.check_interval(z,span)
                conditional=eigvalsh(g,s) if key=='two_contacts' else [g[1,1].real/s[1,1].real]*2
                for z,span in zip(conditional,row['conditional_target_min_max_intervals']):
                    self.check_interval(z,span)

    def test_squared_contact(self):
        result = packet('q05_squared_contact')
        row = result['control']
        n, h, int_h1, edge, second, _, _, v, w = self.model_basis()
        c = np.zeros_like(h)
        for a,b in (edge,second):
            c[a,b] = c[b,a] = 1
        e = c @ c
        np.testing.assert_array_equal(e @ e, e)
        np.testing.assert_array_equal((e @ v).T @ (e @ v), (c @ v).T @ (c @ v))
        u1 = e @ v
        projected = w.T @ u1
        for z,span in zip(eigvalsh(projected.T@projected, u1.T@u1),
                          result['short_time']['conditional_min_max_intervals']):
            self.check_interval(z,span)
        pure_limit = np.sum(projected**2, axis=0) / np.sum(u1**2, axis=0)
        np.testing.assert_allclose(pure_limit,[float(Fraction(p)) for p in result['short_time']['conditional_g_x']],
                                   atol=2e-15,rtol=0)
        # Diagonalize the physical symmetric matrix in unrotated coordinates.
        energy, states = np.linalg.eigh(np.block([[h,e],[e,int_h1/2]]))
        m = (states[n:]*np.exp(-1j*energy)) @ (states[:n].T@v)
        target = w.T @ m
        outside = m - w @ target
        switch = m.conj().T @ m
        good = target.conj().T @ target
        for name, form in [('switch',switch),('switch_and_target',good),
                           ('switch_outside_target',outside.conj().T@outside)]:
            np.testing.assert_allclose(form[np.triu_indices(2)],row['normalized_effects_00_01_11'][name],
                                       atol=3e-15,rtol=0)
            for z,span in zip(np.linalg.eigvalsh(form),row['min_max_probability_intervals'][name]):
                self.check_interval(z,span)
            for z,span in zip(form.diagonal().real,row['g_and_x_probability_intervals'][name]):
                self.check_interval(z,span)
        for z,span in zip(np.linalg.svd(m,compute_uv=False)[::-1],row['singular_value_intervals']):
            self.check_interval(z,span)
        self.check_interval(np.linalg.norm(outside,ord=2),result['leakage_operator_norm_interval'])
        conditional = eigvalsh(good,switch)
        for z,span in zip(conditional,row['conditional_target_min_max_intervals']):
            self.check_interval(z,span)
        ref = packet('q05_two_contact_switch')['two_contacts']
        previous_max = ref['conditional_target_min_max_intervals'][1]
        self.assertEqual(result['reference_conditional_max_interval'],previous_max)
        diff = conditional[0] - np.mean(np.asarray(previous_max,dtype=float))
        self.check_interval(diff,[float(Fraction(s)) for s in result['conditional_probability_gap_interval']])
        self.assertGreater(diff,0)
        self.assertEqual(result['comparison'],'control_min_above_reference_max')

    def test_weak_contact_series(self):
        data = packet('q05_weak_contact')
        n, h, int_h1, edge, second, _, _, v, w = self.model_basis()
        e = np.zeros_like(h)
        for site in (*edge,*second):
            e[site,site] = 1
        small, large = np.linalg.svd(w.T @ e @ v,compute_uv=False)[::-1]
        theta = 7*np.pi/(small+large)
        forecast = np.sin(theta*small)**2
        self.check_interval(small,data['sigma_min'])
        self.check_interval(large,data['sigma_max'])
        self.assertAlmostEqual(theta, float(data['theta'][0]),delta=1e-12)
        self.check_interval(forecast,data['projected_switch_probability'])
        self.assertEqual([r['epsilon'] for r in data['row_results']],['1/8','1/16','1/32','1/64'])
        previous = None
        for idx,row in enumerate(data['row_results']):
            eps = float(Fraction(row['epsilon']))
            duration = theta/eps
            with self.subTest(epsilon=eps):
                self.assertAlmostEqual(duration, float(row['s'][0]),delta=1e-10)
                full = np.block([[h,eps*e],[eps*e,int_h1/2]])
                energy, basis = np.linalg.eigh(full)
                m = (basis[n:]*np.exp(-1j*duration*energy)) @ (basis[:n].T@v)
                target = w.T @ m
                outside = m-w@target
                switch = m.conj().T@m
                good = target.conj().T@target
                leak = np.linalg.svd(outside,compute_uv=False)[0]**2
                pmin = np.linalg.eigvalsh(switch)[0]
                distance = abs(pmin-forecast)
                values = {'p_min_switch':pmin, 'max_joint_leakage':leak, 'abs_switch_error':distance,
                          'min_joint_target':np.linalg.eigvalsh(good)[0],
                          'min_conditional_target':eigvalsh(good,switch)[0]}
                # Large phases amplify eigensolver error; the producer computes rational bounds separately.
                for key,value in values.items():
                    lo,hi = map(float,row[key])
                    self.assertLessEqual(hi-lo,5e-14)
                    self.assertLessEqual(lo-1e-11,value)
                    self.assertLessEqual(value,hi+1e-11)
                ratio = leak/eps**2
                self.assertAlmostEqual(ratio,float(row['leakage_over_epsilon_squared'][0]),delta=1e-8)
                if previous is not None:
                    observed = data['adjacent_changes'][idx-1]
                    self.assertEqual(observed['pair'],[data['row_results'][idx-1]['epsilon'],row['epsilon']])
                    for key,a,b in [('max_joint_leakage',previous[0],leak),
                                    ('abs_switch_error',previous[1],distance)]:
                        self.assertEqual(observed[key], 'decreases' if b<a else 'increases')
                previous=(leak,distance)

    def test_detuning_windows(self):
        from scipy.optimize import brentq

        data = packet('q05_detuning_window')
        n, h, twice_h1, edge, second, _, _, v, w = self.model_basis()
        e = np.zeros_like(h)
        for site in edge + second:
            e[site, site] = 1
        sigma = np.linalg.svd(w.T @ e @ v, compute_uv=False)
        theta = 7*np.pi/sigma.sum()
        q = float(data['threshold'])
        self.assertEqual([r['epsilon'] for r in data['row_results']], ['1/8','1/16','1/32','1/64'])
        for row in data['row_results']:
            eps = float(Fraction(row['epsilon']))
            s = theta/eps

            def joint(delta):
                full = np.block([[h, eps*e], [eps*e, twice_h1/2 + delta*np.eye(n)]])
                energy, eigen = np.linalg.eigh(full)
                b = (w.T @ eigen[n:] * np.exp(-1j*s*energy)) @ (eigen[:n].T @ v)
                return np.linalg.svd(b, compute_uv=False)[-1]**2

            with self.subTest(epsilon=eps):
                f0 = joint(0)
                self.assertAlmostEqual(f0, float(row['resonance_min_joint'][0]), delta=1e-11)
                self.assertAlmostEqual(s, float(row['s'][0]), delta=1e-10)
                if eps == 1/8:
                    self.assertIsNone(row['halfwidth_bracket'])
                    self.assertLess(f0, q)
                    continue
                inner, outer = map(float, row['halfwidth_bracket'])
                self.assertGreaterEqual(float(row['interior_probability_lower']), q)
                self.assertLess(outer-inner, 1e-10)
                for sign in (-1, 1):
                    for x in np.linspace(0, inner, 9):
                        self.assertGreater(joint(sign*x), q)
                    for x, key in [(inner,'min_joint_at_inner'), (outer,'min_joint_at_outer')]:
                        self.assertAlmostEqual(joint(sign*x), float(row[key][0]), delta=1e-11)
                    self.assertLess(joint(sign*outer), q)
                    root = brentq(lambda x: joint(sign*x)-q, 0, outer, xtol=1e-16)
                    self.assertLess(inner, root)
                    self.assertLess(root, outer)
                if eps == 1/64:
                    def projected(delta):
                        omega2 = sigma**2 + (delta/(2*eps))**2
                        return min(sigma**2/omega2 * np.sin(theta*np.sqrt(omega2))**2)
                    reduced = brentq(lambda x: projected(x)-q, 0, outer, xtol=1e-16)
                    self.assertAlmostEqual(reduced, 0.000059841197, delta=1e-12)
                    self.assertLess(reduced, inner)

    def test_uniform_readout_windows(self):
        from scipy.optimize import brentq

        data = packet('q05_readout_window')
        n, h, twice_h1, edge, second, _, _, v, w = self.model_basis()
        e = np.zeros_like(h)
        for site in edge+second:
            e[site,site] = 1
        theta = 7*np.pi/np.linalg.svd(w.T@e@v,compute_uv=False).sum()
        D = float(data['delta_band'][1])
        q = float(data['threshold'])
        self.assertEqual(D, 5e-5)
        for d, row in zip((8,16,32,64),data['row_results'],strict=True):
            s0 = theta*d
            self.assertEqual(row['epsilon'],f'1/{d}')
            def at_delta(delta):
                k = np.block([[h,e/d],[e/d,twice_h1/2+delta*np.eye(n)]])
                ev,vec = np.linalg.eigh(k)
                source,target = vec[:n].T@v,w.T@vec[n:]
                return lambda s: np.linalg.svd((target*np.exp(-1j*ev*s))@source,compute_uv=False)[-1]**2
            with self.subTest(d=d):
                if d==8:
                    self.assertLess(at_delta(0)(s0),q)
                    self.assertAlmostEqual(at_delta(0)(s0),float(row['nominal_resonance'][0]),delta=2e-12)
                    continue
                left,right = map(float,row['guaranteed_readout_s'])
                for delta in np.linspace(-D,D,17):
                    joint = at_delta(delta)
                    self.assertGreaterEqual(min(joint(s) for s in np.linspace(left,right,23)),q)
                for name,sign in [('early',-1),('late',1)]:
                    side = row[name]
                    inner,outer = map(float,side['offset_inner_outer'])
                    self.assertLessEqual(outer-inner,0.001)
                    self.assertAlmostEqual(s0+sign*inner,left if sign<0 else right,delta=1e-10)
                    self.assertGreaterEqual(float(side['rectangle_minimum_lower']),q)
                    witness = float(Fraction(side['exterior_detuning_witness']))
                    for delta in (witness,-witness):
                        joint = at_delta(delta)
                        p = joint(s0+sign*outer)
                        self.assertLess(p,q)
                        self.assertLessEqual(p,float(side['exterior_witness_upper'])+2e-12)
                        root = brentq(lambda t:joint(s0+sign*t)-q,inner,outer,xtol=1e-10)
                        self.assertLess(inner,root)
                        self.assertLess(root,outer)
                if d==64:
                    p = at_delta(D)
                    for eta,bracket in row['joint_at_positive_band_edge_relative_lateness'].items():
                        self.assertAlmostEqual(p(s0*(1+float(Fraction(eta)))),float(bracket[0]),delta=2e-12)
        for name in ('early','late'):
            expected = min(Fraction(r[name]['guaranteed_relative_percent']) for r in data['row_results'][1:])
            self.assertEqual(Fraction(data['common_allowed_percent_for_16_32_64'][name]),expected)

    def test_bernstein_interior_energy_minimum(self):
        import runpy

        check = runpy.run_path('experiments/EXP-q05-readout-window/check.py')
        grid,degree = check['GRID'],check['DEG']
        # The worst point 1/3 lies between the producer's equispaced nodes.
        forms = []
        for j in range(degree+1):
            x = Fraction(j,degree)
            p = Fraction(3,4)+(x-Fraction(1,3))**2/4
            forms.append((int(grid*p),0,0,grid))
        lo,hi,x = check['energy_minimum'](forms,(1,1),check['inverse_collocation']())
        self.assertLessEqual(lo,Fraction(3,4))
        self.assertGreaterEqual(hi,Fraction(3,4))
        self.assertLessEqual(hi-lo,Fraction(1,10**10))
        self.assertLess(abs(x-Fraction(1,3)),Fraction(1,1000))

    def test_midpoint_detuning_reversal(self):
        from scipy.linalg import expm
        from scipy.optimize import brentq

        packet_data = packet('q05_detuning_reversal')
        n,h,twice_h1,edge,second,_,_,v,w = self.model_basis()
        contact = np.zeros_like(h)
        for site in edge+second:
            contact[site,site] = 1
        sigma = np.linalg.svd(w.T@contact@v,compute_uv=False)
        theta = 7*np.pi/sigma.sum()
        D = float(packet_data['amplitude_range'][1])
        self.assertEqual(D,5e-5)
        primary = packet_data['primary_comparison']
        self.assertEqual(primary['readout_over_nominal'],'124/125')
        self.assertEqual(primary['threshold_verdict'],'constant_below_and_reversal_at_or_above')

        for d,row in zip((8,16,32,64),packet_data['row_results'],strict=True):
            self.assertEqual(row['epsilon'],f'1/{d}')
            s0 = d*theta
            def spectral(delta):
                return np.linalg.eigh(np.block([[h,contact/d],[contact/d,twice_h1/2+delta*np.eye(n)]]))
            def sequence(a,b):
                e1,u1 = spectral(a)
                e2,u2 = spectral(b)
                at_switch = (u1*np.exp(-1j*e1*s0/2))@(u1[:n].T@v)
                columns = u2.T@at_switch
                return lambda s: (u2[n:]*np.exp(-1j*e2*(s-s0/2)))@columns
            def success(switched):
                return np.linalg.svd(w.T@switched,compute_uv=False)[-1]**2

            with self.subTest(epsilon=row['epsilon']):
                if d==8:
                    val = success(sequence(0,0)(s0))
                    self.assertAlmostEqual(val,float(row['nominal_resonance'][0]),delta=3e-12)
                    self.assertLess(val,.99)
                    continue
                left,right = map(float,row['guaranteed_readout_s'])
                for a in np.linspace(-D,D,17):
                    propagate = sequence(a,-a)
                    self.assertGreaterEqual(min(success(propagate(s)) for s in np.linspace(left,right,21)),.99)
                for key,sign in [('early',-1),('late',1)]:
                    side = row[key]
                    inner,outer = map(float,side['offset_inner_outer'])
                    self.assertLess(outer-inner,.001)
                    self.assertAlmostEqual(s0+sign*inner,left if sign<0 else right,delta=1e-10)
                    self.assertGreaterEqual(float(side['rectangle_minimum_lower']),.99)
                    witness = float(Fraction(side['exterior_detuning_witness']))
                    for a in (witness,-witness):
                        propagate = sequence(a,-a)
                        def margin(t):
                            return success(propagate(s0+sign*t))-.99
                        self.assertLess(margin(outer),0)
                        self.assertLessEqual(margin(outer)+.99,float(side['exterior_witness_upper'])+3e-12)
                        root = brentq(margin,inner,outer,xtol=1e-10)
                        self.assertLess(inner,root)
                        self.assertLess(root,outer)
                if d==64:
                    s = float(Fraction(primary['readout_over_nominal']))*s0
                    for name,a,b in [('zero',0,0),('constant',D,D),('reversal',D,-D)]:
                        switched = sequence(a,b)(s)
                        outside = switched-w@(w.T@switched)
                        full = primary['full'][name]
                        for val,key in [(success(switched),'joint_min'),
                                        (np.linalg.norm(outside,ord=2)**2,'switched_leak_max')]:
                            lo,hi = map(float,full[key])
                            self.assertGreaterEqual(val,lo-3e-12)
                            self.assertLessEqual(val,hi+3e-12)
                            self.assertLess(hi-lo,1e-12)
                        predicted = []
                        for z in sigma:
                            def two_level(detuning):
                                return np.array([[0,z/d],[z/d,detuning]])
                            op = expm(-1j*(s-s0/2)*two_level(b))@expm(-1j*(s0/2)*two_level(a))
                            predicted.append(abs(op[1,0])**2)
                        self.assertAlmostEqual(100*min(predicted),float(primary['projected_joint_percent_forecast'][name]),delta=.0000051)
        for key in ('early','late'):
            expected = min(Fraction(r[key]['guaranteed_relative_percent']) for r in packet_data['row_results'][1:])
            self.assertEqual(Fraction(packet_data['common_allowed_percent_for_16_32_64'][key]),expected)

    def test_switch_time_band(self):
        from scipy.linalg import expm
        from scipy.optimize import brentq

        data = packet('q05_reversal_time')
        n,h,twice_h1,edge,second,_,_,v,w = self.model_basis()
        e = np.zeros_like(h)
        for site in edge+second:
            e[site,site] = 1
        sigma = np.linalg.svd(w.T@e@v,compute_uv=False)
        s0 = 64*7*np.pi/sigma.sum()
        T = float(Fraction(data['fixed_readout_over_nominal']))
        D = float(data['amplitude_range'][1])
        self.assertEqual((data['epsilon'],T,D),('1/64',.992,5e-5))
        q = float(data['threshold'])
        def sequence(a):
            def diagonal(delta):
                return np.linalg.eigh(np.block([[h,e/64],[e/64,twice_h1/2+delta*np.eye(n)]]))
            ep,vp = diagonal(a)
            em,vm = diagonal(-a)
            start = vp[:n].T@v
            transition = vm.T@vp
            def switched(r):
                first = transition@(np.exp(-1j*r*s0*ep)[:,None]*start)
                return (vm[n:]*np.exp(-1j*(T-r)*s0*em))@first
            return switched
        def joint(sw):
            return np.linalg.svd(w.T@sw,compute_uv=False)[-1]**2
        def enclosed(z,interval):
            lo,hi = map(float,interval)
            self.assertLessEqual(lo-3e-12,z)
            self.assertLessEqual(z,hi+3e-12)

        controls = data['controls_at_max_amplitude']
        for name,row in controls.items():
            r = float(Fraction(name))
            sw = sequence(D)(r)
            enclosed(joint(sw),row['joint_min'])
            enclosed(np.linalg.norm(sw-w@(w.T@sw),2)**2,row['switched_leak_max'])
            forecast = []
            for sv in sigma:
                def projected(a):
                    return np.array([[0,sv/64],[sv/64,a]])
                u = expm(-1j*(T-r)*s0*projected(-D))@expm(-1j*r*s0*projected(D))
                forecast.append(abs(u[1,0])**2)
            self.assertAlmostEqual(100*min(forecast),float(row['projected_joint_percent_forecast']),delta=.0000051)
        self.assertLess(float(controls['1/20']['joint_min'][1]),q)
        self.assertGreater(float(controls['1/10']['joint_min'][0]),q)
        left,right = map(float,data['guaranteed_switch_fraction'])
        for a in np.linspace(-D,D,17):
            series = sequence(a)
            self.assertGreater(min(joint(series(r)) for r in np.linspace(left,right,65)),q)
        for name,inner,opposite in [('left_edge',left,right),('right_edge',right,left)]:
            row = data[name]
            outer = float(row['outer_r'])
            self.assertEqual(float(row['inner_r']),inner)
            self.assertLess((outer-inner)*(opposite-inner),0)
            self.assertLessEqual(abs(outer-inner),.00001)
            self.assertGreaterEqual(float(row['interior_probability_lower']),q)
            aw = float(Fraction(row['exterior_amplitude']))
            self.assertLessEqual(abs(aw),D)
            for a in (aw,-aw):
                series = sequence(a)
                fail = joint(series(outer))
                self.assertLess(fail,q)
                self.assertLessEqual(fail,float(row['exterior_witness_upper'])+3e-12)
                low,high = sorted((inner,outer))
                root = brentq(lambda r:joint(series(r))-q,low,high,xtol=1e-13)
                self.assertLess(low,root)
                self.assertLess(root,high)
        self.assertLessEqual(left,.4686)
        self.assertGreaterEqual(right,.5314)
        self.assertAlmostEqual(float(data['allowed_fraction_before_after_midpoint'][0]),.5-left)
        self.assertAlmostEqual(float(data['allowed_fraction_before_after_midpoint'][1]),right-.5)
