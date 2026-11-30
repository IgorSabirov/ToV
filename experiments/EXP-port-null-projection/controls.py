"""Independent radius crossings and timelike signal reception in the same plane wave."""
import math

from scipy.integrate import solve_ivp


def crossed_cuts(shells, weyl):
    state = (0., 1., 0., 1.)
    records = []
    elapsed = 0.
    for radius, ricci in shells:
        def slopes(t, v):
            x, dx, y, dy = v
            return dx, -(ricci/2+weyl)*x, dy, -(ricci/2-weyl)*y

        def at_cut(t, v):
            return v[0]*v[2] - radius**2
        at_cut.terminal = True
        at_cut.direction = 1
        sol = solve_ivp(slopes, (0, 0.6), state, method='DOP853', events=at_cut,
                        rtol=1e-12, atol=1e-14)
        if not sol.success or len(sol.t_events[0]) != 1:
            raise ValueError('Expected one outward crossing')
        du = sol.t_events[0][0]
        elapsed += du
        state = sol.y_events[0][0]
        x, dx, y, dy = state
        records.append(dict(delta_u=du, u=elapsed, p=(dx*y+x*dy)/(2*radius), qbar_xx=x/y))
    return records


def ratio(cuts):
    return cuts[2]['delta_u']/cuts[1]['delta_u']


def screen_test(history, x):
    base = history(x, 'middle', 0)
    shells = [(r['rho'], r['Rkk']) for r in base]
    reference = ratio(base)
    rows = {}
    errors = []
    for w in (-0.55, 0., 0.05, 0.10, 0.25, 0.40, 0.55):
        analytic = history(x, 'middle', w)
        ode = crossed_cuts(shells, w)
        errors.extend(abs(a[k]-b[k]) for a,b in zip(analytic,ode) for k in b)
        rows[str(w)] = dict(ratio=ratio(ode), fraction=ratio(ode)/reference-1,
                            qbar_xx=ode[-1]['qbar_xx'], p=ode[-1]['p'])
    a, b = rows['0.05'], rows['0.1']
    interval_order = math.log(b['fraction']/a['fraction'], 2)
    shape_order = math.log(math.log(b['qbar_xx'])/math.log(a['qbar_xx']), 2)
    positive, negative = rows['0.55'], rows['-0.55']
    assertions = dict(independent_event_solver=max(errors)<1e-10,
        screen_axis_exchange=abs(negative['ratio']-positive['ratio'])<1e-12 and
            abs(negative['qbar_xx']*positive['qbar_xx']-1)<1e-12,
        weak_screen_orders=abs(interval_order-2)<0.01 and abs(shape_order-1)<0.01,
        threshold_depends_on_W=0<rows['0.4']['fraction']<0.001<positive['fraction'])
    return dict(rows=rows,maximum_absolute_ODE_difference=max(errors),
                weak_orders=dict(interval=interval_order,log_shape=shape_order)), assertions


def receive(cuts, mass, rapidity, energy_ratio):
    # On the axis t=(v+u)/sqrt(2), z=(v-u)/sqrt(2). Incoming signals travel toward +z.
    # The second signal also deposits its entire energy. Its energy is specified in the
    # pre-impact detector rest frame, so its coordinate energy is E*exp(rapidity).
    t = math.sqrt(2)*cuts[0]
    z = 0.
    energy = mass*math.cosh(rapidity)
    momentum = mass*math.sinh(rapidity)
    lab_photon = energy_ratio*mass*math.exp(rapidity)
    delays = []
    for target in cuts[1:]:
        speed = momentum/energy
        dt = (math.sqrt(2)*target-(t-z))/(1-speed)
        dz = speed*dt
        delays.append(math.sqrt(dt**2-dz**2))
        t, z = t+dt, z+dz
        if len(delays)==1:
            energy += lab_photon
            momentum += lab_photon
    return delays, math.sqrt(energy**2-momentum**2)/mass


def recoil_test(cuts):
    rows = []
    errors = []
    mass_errors = []
    for mass in (1., 2.5):
        for eta in (-0.4, 0., 0.4):
            for chi in (0., 0.05, 0.125, 0.25):
                (first, second), mass_ratio = receive(cuts, mass, eta, chi)
                no_recoil = first*(cuts[2]-cuts[1])/(cuts[1]-cuts[0])
                predicted = no_recoil*math.sqrt(1+2*chi)
                errors.append(abs(predicted-second))
                mass_errors.append(abs(mass_ratio-math.sqrt(1+2*chi)))
                if mass==1 and eta==0:
                    rows.append(dict(E_over_M=chi, first=first, second=second,
                                     second_from_first=predicted, final_mass_over_initial=mass_ratio))
    checks = dict(free_clock_and_absorption=max(errors)<1e-12 and max(mass_errors)<1e-12,
                  same_preparation=len({r['first'] for r in rows})==1 and
                                  rows[0]['second']<rows[1]['second']<rows[2]['second']<rows[3]['second'])
    return dict(at_rest=rows, max_prediction_error=max(errors), max_mass_ratio_error=max(mass_errors)), checks
