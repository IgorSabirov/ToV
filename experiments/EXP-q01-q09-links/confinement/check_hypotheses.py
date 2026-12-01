"""Run from any directory with Python 3.11+, NumPy and SciPy."""
from collections import Counter
from hashlib import sha256
from math import atan2, exp, pi, sqrt
from pathlib import Path
import json

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from donors import photometer as adm, predict, check, q01


HERE = Path(__file__).resolve().parent
N, SHORT = 24, 4
L0 = adm.PERIOD
TARGETS = (1.02, 1.06, 1.10)
K0 = 0.25  # In units h of the Q01 source.
DENSITY_COUPLING = 0.25  # response to rho/rho0 - 1; illustrative trial


def read_length(tag, time, steps, finest):
    events, constraint = adm.records(tag, time, [finest//2, finest], steps)
    return check.estimate(events)[1], events, constraint


def from_optics(tag, length, steps, finest):
    return brentq(lambda t: read_length(tag, t, steps, finest)[0] - length,
                  0.0, 0.15, xtol=5e-14)


def independent_dynamics(tag):
    # c, two expansion rates, scalar field, scalar velocity, and log transverse scale.
    init = (1., 1., 1., 0., 2., 0.) if tag == 'A' else (1., 1., 1., 2., 0., 0.)
    def rhs(t, x):
        return (*predict.expansion_rates(x[:5]), x[1])
    sol = solve_ivp(rhs, (0, .55), init, method='DOP853', rtol=1e-12, atol=1e-14,
                    max_step=.01, dense_output=True)
    assert sol.success
    return sol.sol


def arrival(tag, t, den, time_steps, ray_steps):
    # Integrate Hamilton's equations and the forward null ray in fractional winding.
    start = adm.advance(lambda x: adm.canonical(x)[0], adm.initial(tag), t, time_steps)
    def flow(x):
        dtdq = L0 * exp(x[1])
        return (*[v*dtdq for v in adm.canonical(x[:6])[0]], dtdq)
    return adm.advance(flow, (*start, t), 1/den, ray_steps)[-1]


def transverse_area(tag, t, finest=1024):
    # The two coordinate diagonals at z=0 stay in that plane by Sol symmetry.
    # Full spatial light-ray Hamiltonian is retained for the direction and port checks.
    start = adm.advance(lambda x: adm.canonical(x)[0], adm.initial(tag), t, 512)
    estimates, records = [], {}
    for sign in (1, -1):
        px, py = 1/sqrt(2), sign/sqrt(2)
        def flow(state):
            alpha, gamma = state[:2]
            x, y, z, pz, clock = state[6:]
            xx, yy, zz = exp(2*z-2*alpha), exp(-2*z-2*alpha), exp(-2*gamma)
            energy = sqrt(xx*px**2 + yy*py**2 + zz*pz**2)
            vx, vy, vz = xx*px/energy, yy*py/energy, zz*pz/energy
            dpz = (yy*py**2-xx*px**2)/energy
            dt_ds = sqrt(2)/(vx+sign*vy)
            return tuple(dt_ds*v for v in (*adm.canonical(state[:6])[0],vx,vy,vz,dpz,1.))
        detector = []
        for n in (finest//2, finest):
            state = (*start,0.,0.,0.,0.,t)
            stamps=[t]
            for station in (1,2):
                state=adm.advance(flow,state,1/n,12)
                x,y,z=state[6:9]
                assert max(abs(x-station*px/n),abs(y-station*py/n),abs(z)) < 1e-12
                stamps.append(state[-1])
            detector.append(dict(N=n, proper_times=stamps))
        estimates.append(check.estimate(detector)[1])
        records[str(sign)] = detector
    return estimates[0]*estimates[1], records


def phase_signal(tag, stationary=False):
    # In the test rotor with fixed flux the phase speed obeys d(ln w)/dt=W-2U.
    # The spectral gap at the common initial slice fixes the sole time scale.
    init = (1.,1.,1.,0.,2.) if tag=='A' else (1.,1.,1.,2.,0.)
    omega0 = 4*N*K0/3
    def rhs(t,x):
        c,u,w,field,velocity,rate,cosine,sine=x
        geometry=(0.,)*5 if stationary else predict.expansion_rates(x[:5])
        d_rate=0. if stationary else (w-2*u)*rate
        return (*geometry,d_rate,-rate*sine,rate*cosine)
    sol=solve_ivp(rhs,(0.,.20),(*init,omega0,1.,0.),method='DOP853',
                  rtol=1e-12,atol=1e-14,max_step=.005,dense_output=True)
    assert sol.success
    return sol.sol


def decode_phase(records):
    def estimate(pair):
        (t0,x0,y0),(t1,x1,y1)=pair
        return atan2(y1*x0-x1*y0, x1*x0+y1*y0)/(t1-t0)
    coarse,fine=(estimate(pair) for pair in records)
    return (4*fine-coarse)/3


def phase_records(signal,t):
    return [[[point,*map(float,signal(point)[-2:])] for point in (t-half,t+half)]
            for half in (.001,.0005)]


def sample(tag, time, independent):
    events_length, events, constraint = read_length(tag, time, 512, 1024)
    alpha, gamma, pa, pc, phi, pf = adm.advance(
        lambda x: adm.canonical(x)[0], adm.initial(tag), time, 512)
    c = exp(gamma)
    area = exp(2*alpha)  # fixed comoving transverse patch, area in units of initial area
    phidot = pf/(area*c)
    density, pressure = (phidot**2+phi**2)/2, (phidot**2-phi**2)/2
    area_read, transverse_stamps = transverse_area(tag,time)
    coarse_area_read, _ = transverse_area(tag,time,512)
    assert max(abs(area_read-area), abs(area_read-coarse_area_read)) < 5e-8
    other = independent(time)
    assert max(abs(area-exp(2*other[5])), abs(c-other[0]),
               abs(phidot-other[4]), abs(phi-other[3])) < 1e-8
    assert abs(events_length-L0*c) < 1e-8 and constraint < 1e-8
    # Raw interval from an emitting station to a comoving receiver at q=4/24.
    end_time = arrival(tag, time, N//SHORT, 512, 96)
    coarse_end = arrival(tag, time, N//SHORT, 256, 48)
    def reached(t):
        return quad(lambda x: 1/(L0*independent(x)[0]), time, t,
                    epsabs=1e-13)[0] - SHORT/N
    other_end = brentq(reached, time, .55, xtol=1e-13)
    assert max(abs(end_time-other_end), abs(end_time-coarse_end)) < 1e-8
    # All ratios are K/K0. On the homogeneous ring these are also V/V0 and omega/omega0.
    # The electric-area trial holds the total flux through a comoving cross-section fixed.
    prices = dict(edge=1., length=c, electric_area=c/area,
                  density=c*(1+DENSITY_COUPLING*(density/2-1)))
    phase_data=phase_records(phase_signal(tag),time)
    phase_ratio=decode_phase(phase_data)/(4*N*K0/3)
    optical_ratio=(events_length/L0)/area_read
    assert abs(phase_ratio-optical_ratio)<1e-8
    assert abs(decode_phase(phase_records(phase_signal(tag,True),time))/(4*N*K0/3)-1)<1e-9
    return dict(phase_records=phase_data, rotor_frequency_ratio=phase_ratio,
                optical_rotor_prediction=optical_ratio, launch_time=time, circumference=events_length, pair_arc=events_length*SHORT/N,
                stamps=events, transverse_area=area, transverse_area_by_clocks=area_read,
                transverse_stamps=transverse_stamps, density=density, pressure=pressure,
                spatial_scalar=-2/c**2, price_ratios=prices, last_event_time=end_time,
                flight_interval=end_time-time, flight_error=abs(end_time-other_end),
                launch_constraint=constraint)


def same_length(target, dynamics):
    result = {}
    for tag in ('A', 'B'):
        time = from_optics(tag, target, 512, 1024)
        coarser_time = from_optics(tag, target, 256, 512)
        theory_time = brentq(lambda t: L0*dynamics[tag](t)[0]-target, 0., .15, xtol=1e-14)
        assert abs(time-theory_time) < 1e-8 and abs(coarser_time-time) < 5e-8
        result[tag] = dict(**sample(tag, time, dynamics[tag]), independent_time=theory_time,
                           coarse_time=coarser_time)
    assert abs(result['A']['spatial_scalar']-result['B']['spatial_scalar']) < 3e-8
    return result


def ring_tests():
    # Check exact arc sums without using the SU(3) implementation, then compare its trace.
    from fractions import Fraction as F
    def pair(word, start, coupling):
        bits = [int(x == '1') for x in word]
        m = [all(bits[(j+k)%N] for k in range(4)) for j in range(N)]
        costs = [F(1,4)*(1+coupling*mi) for mi in m]
        price = sum(costs[(start+k)%N] for k in range(SHORT))
        return F(4,3)*min(price,sum(costs)-price), F(4,3)*sum(costs)
    a, b = q01.WORDS
    rows = {}
    for lam in [F(-1,2), F(0), F(1,2)]:
        rows[str(lam)] = [str(pair(w,0,lam)[0]) for w in (a,b)]
    contrast = [pair(a,i,F(1,2))[0]-pair(b,i,F(1,2))[0] for i in range(N)]
    signs = Counter(int(x>0)-int(x<0) for x in contrast)
    pots = [pair(a,i,F(1,2)) for i in range(N)]
    assert signs=={-1:4,0:13,1:7} and sum(contrast)/24==F(1,36)
    assert rows=={'-1/2':['5/6','1'],'0':['4/3','4/3'],'1/2':['11/6','5/3']}
    exact_positions = {}
    for i,(v,gap) in enumerate(pots):
        exact_positions.setdefault(str(v),i)
    return dict(static_pairs=rows, translated_signs=dict(signs), mean=str(sum(contrast)/24),
                A_loop_gap_h=str(pots[0][1]), A_local_pair_positions=exact_positions)


def main():
    dynamics = {tag:independent_dynamics(tag) for tag in ('A','B')}
    matched = {str(t):same_length(t,dynamics) for t in TARGETS}
    common = {tag:sample(tag,.15,dynamics[tag]) for tag in ('A','B')}
    d = pi*(sqrt(11/8)+sqrt(7))/2
    old_contrast = common['A']['circumference']-common['B']['circumference']
    quadratic = -L0*(.15**2)
    results = dict(
        inputs=dict(edges=N, short_edges=SHORT, L0=L0, targets=TARGETS, K0=K0,
                    trial_density_coupling=DENSITY_COUPLING),
        same_length=matched, same_time=common, rings=ring_tests(),
        clocks=dict(d=d, sequential_events=(4**7-1)//3, sequential=d*(4**7-1)/3,
                    simultaneous=7*d, summable=8*d/7),
        quadratic=dict(approx=quadratic, measured=old_contrast,
                       frac_remainder=abs((old_contrast-quadratic)/quadratic)),
        donors={p.name:sha256(p.read_bytes()).hexdigest()
                for p in sorted((HERE/'donors').glob('*.py'))})
    (HERE/'results.json').write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n')
    for label, data in list(matched.items())+[('time=.15', common)]:
        print(label)
        for tag,x in data.items():
            print(tag, *[round(x[k],11) for k in ('launch_time','circumference','transverse_area','density',
                                                 'pressure','spatial_scalar','flight_interval')],
                  {k:round(v,10) for k,v in x['price_ratios'].items()})
        print('B/A prices', {k:round(v/data['A']['price_ratios'][k],10)
                             for k,v in data['B']['price_ratios'].items()})
    print(results['rings'], results['clocks'], results['quadratic'])


if __name__=='__main__':
    main()
