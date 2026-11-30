"""Integrate one metric null cone in the native CCC time and FLRW proper time."""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DRIFT = ROOT / "provenance/SRC-CCC-DRIFT/plan.json"
CUTS = (0.5, 0.625, 0.75, 0.875, 1.0)
J = CUTS[0]  # conserved comoving momentum for unit emission frequency
TOL = 2e-7


def integral_power(start, stop, exponent):
    """Integral of A**(exponent - 1) dA, including the logarithmic case."""
    log_ratio = math.log(stop / start)
    if exponent == 0:
        return log_ratio
    return start**exponent * math.expm1(exponent * log_ratio) / exponent


def cut_times(scale, n, beta):
    # Both time origins are at A=1, where f=1. Units are Hc^{-1}.
    tau = -integral_power(scale, 1, n)
    t = math.log1p(beta * tau) / beta if beta else tau
    return t, tau


def rk4(rhs, start, end, state, count):
    def shifted(y, delta, k):
        return tuple(v + delta * dv for v, dv in zip(y, k))

    step = (end - start) / count
    for i in range(count):
        time = start + i * step
        k1 = rhs(time, state)
        k2 = rhs(time + step / 2, shifted(state, step / 2, k1))
        k3 = rhs(time + step / 2, shifted(state, step / 2, k2))
        k4 = rhs(time + step, shifted(state, step, k3))
        state = tuple(v + step * (a + 2*b + 2*c + d) / 6
                      for v, a, b, c, d in zip(state, k1, k2, k3, k4))
    return state


def solve(w, beta, steps_per_bin):
    n = 1.5 * (1 + w)
    t0, tau0 = cut_times(J, n, beta)
    f0 = math.exp(beta * t0)
    e0 = J**(-2*n)  # K E_em / Hc^2, K=8 pi G0/(3 c0^2)

    # State = scale, density, k^time, affine interval, chi, Sachs radius,
    # d(radius)/d(affine), and a diagnostic integral omitting the lapse.
    native = (J/f0, e0*f0**2, 1/f0, 0., 0., 0., 1., 0.)
    proper = (J, e0, 1., 0., 0., 0., 1., 0.)

    def native_rhs(t, state):
        a, eps, kt, _, _, radius, slope, _ = state
        f = math.exp(beta*t)
        h = math.sqrt(eps) - beta
        p = w*eps
        ricci = 3*(eps+p)*kt**2
        return (a*h, -3*h*(eps+p)-beta*(eps+3*p), -(h+2*beta)*kt,
                1/kt, 1/a, slope/kt, -ricci*radius/(2*kt), a*f/J)

    def proper_rhs(tau, state):
        A, E, omega, _, _, radius, slope, _ = state
        h = math.sqrt(E)
        P = w*E
        ricci = 3*(E+P)*omega**2
        return (A*h, -3*h*(E+P), -h*omega, 1/omega, 1/A, slope/omega,
                -ricci*radius/(2*omega), A/J)

    rows = []
    error = 0.
    chart_error = 0.
    last_t, last_tau = t0, tau0
    for cut in CUTS:
        t, tau = cut_times(cut, n, beta)
        if cut != J:
            native = rk4(native_rhs, last_t, t, native, steps_per_bin)
            proper = rk4(proper_rhs, last_tau, tau, proper, steps_per_bin)
        last_t, last_tau = t, tau
        f = math.exp(beta*t)
        chi_exact = integral_power(J, cut, n-1)
        rho_exact = cut*chi_exact
        omega_exact = J/cut
        hubble = cut**(-n)
        # Geometry alone gives -2 dH/dtau times omega**2 on the flat metric.
        ricci_geom = 2*n*hubble**2 * omega_exact**2
        exact = (cut, hubble**2, omega_exact, integral_power(J, cut, n+1)/J,
                 chi_exact, rho_exact, omega_exact*(1+hubble*rho_exact), ricci_geom)
        ricci_t = 3*(1+w)*native[1]*native[2]**2
        ricci_tau = 3*(1+w)*proper[1]*proper[2]**2
        native_obs = (native[0]*f, native[1]/f**2, native[2]*f, *native[3:7], ricci_t)
        proper_obs = (*proper[:7], ricci_tau)
        error = max(error, *(abs(v-ref) for obs in (native_obs, proper_obs)
                             for v, ref in zip(obs, exact)))
        chart_error = max(chart_error, *(abs(a-b) for a,b in zip(native_obs, proper_obs)))
        rows.append(dict(A=cut, t=t, tau=tau, f=f, lambda_t=native[3],
                         lambda_tau=proper[3], radius_Sachs=proper[5],
                         radius_metric=proper[0]*proper[4], slope=proper[6],
                         Rkk_t=ricci_t, Rkk_tau=ricci_tau, Rkk_geometry=ricci_geom))
    return dict(w=w, beta=beta, cuts=rows, delta_t=-t0, delta_tau=-tau0,
                lambda_without_lapse=native[7], max_reference_error=error,
                max_chart_difference=chart_error)


def main(profile):
    params = json.loads(DRIFT.read_text())["inputs"]
    hc = float(params["Hc_km_s_Mpc"])/float(params["Mpc_km"])
    beta = float(params["alpha_over_Hc"])
    steps = 128 if profile == "deep" else 64  # per interval between matching cuts
    cases = [("radiation", 1/3, beta), ("dust", 0., beta),
             ("vacuum_energy", -1., beta), ("radiation_zero_drift", 1/3, 0.)]
    full = {name: solve(w, b, steps) for name, w, b in cases}
    coarse_errors = {name: solve(w, b, steps//2)["max_reference_error"]
                     for name, w, b in cases}
    rad = full["radiation"]["cuts"][-1]
    vacuum = full["vacuum_energy"]["cuts"][-1]
    no_drift = full["radiation_zero_drift"]["cuts"][-1]
    checks = {
        "connections_agree_at_five_matched_cuts":
            all(run["max_chart_difference"] < TOL for run in full.values()),
        "both_solutions_match_metric_quadratures_and_Ricci":
            all(run["max_reference_error"] < TOL for run in full.values()),
        "fourth_order_refinement":
            all(coarse_errors[k] > 8*r["max_reference_error"] for k, r in full.items()),
        "radiation_sachs_focusing":
            max(abs(rad["lambda_t"]-7/12), abs(rad["radius_Sachs"]-.5),
                abs(rad["slope"]-.75)) < TOL,
        "vacuum_energy_has_no_null_focusing":
            abs(vacuum["lambda_tau"]-vacuum["radius_Sachs"]) < TOL
            and abs(vacuum["Rkk_tau"]) < TOL,
        "drift_cancels_at_fixed_metric_cuts":
            abs(no_drift["lambda_t"]-rad["lambda_t"]) < TOL,
        "omitting_the_lapse_changes_the_ray_integral":
            abs(full["radiation"]["lambda_without_lapse"]-rad["lambda_t"]) > .03,
    }
    return dict(assertions=checks, Hc_per_second=hc, alpha_per_second=hc*beta,
                steps_per_bin=steps, tolerance=TOL, coarse_errors=coarse_errors, cases=full)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    output = main(parser.parse_args().profile)
    print(json.dumps(output, sort_keys=True))
    raise SystemExit(0 if all(output["assertions"].values()) else 1)
