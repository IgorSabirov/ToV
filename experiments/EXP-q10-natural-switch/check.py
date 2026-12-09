"""Named states, cut forecasts, receiver cross-checks and acquisition controls."""
import argparse
import json
import numpy
import scipy
import receiver
import math
import sys
from fractions import Fraction
from pathlib import Path

from scipy.integrate import quad

sys.path.insert(0, str(Path("experiments/EXP-q10-lorentz").resolve()))
from axis import trial
from seams import R, TABLES, contact, prepare, source, transport


def seam_gap(ring):
    names = [name for name, _ in ring]
    bits = [s & 3 for _, s in ring]
    n = len(ring)
    left, right = [i for i in range(n) if (bits[i], bits[(i + 1) % n]) == (1, 2)]
    edges = [(names[i], names[(i + 1) % n]) for i in (left, right)]
    return edges, min(right - left, n - (right - left))


def projected(t):
    return t[0] - 2*t[1] + t[2]


def cut_time(radius, switch, before, after):
    def inv_slope(r):
        slope2 = 1 - before*min(r, switch)**2/2 - after*max(0, r*r - switch*switch)/2
        if slope2 <= 0:
            raise ValueError("Outside the expanding branch")
        return 1/math.sqrt(slope2)
    points = [switch] if 0 < switch < radius else []
    return quad(inv_slope, 0, radius, points=points, epsabs=1e-13, epsrel=1e-13)[0]


def check(profile):
    reg = json.loads(Path(__file__).with_name('registration.json').read_text())
    words = [reg[k] for k in ('calibration_word','rearranged_word','trial_word')]
    radii, chi = reg['receiver_radii'], reg['chi']
    cases, frames = [], ((-0.5, 0., 0.5) if profile == 'deep' else (0.,))
    recoil = math.sqrt(1 + 2*chi)
    calibration = prepare(words[0], [tuple(p) for p in reg["carriers"]])
    _, d0 = seam_gap(calibration.ring)
    s0 = reg["radius_at_two_edges"]
    f0 = math.sqrt(float(projected(source(calibration))) / 2)
    u0 = math.asin(f0*s0)/f0
    rows, max_error, flat_error = 0, 0., 0.
    tensors = []

    for case, word in enumerate(words):
        initial = prepare(word, [tuple(p) for p in reg["carriers"]])
        edges, d = seam_gap(initial.ring)
        assert d == (2 if case == 0 else 3)
        for shift in range(len(word)):
            rotated = initial.ring[shift:] + initial.ring[:shift]
            assert set(seam_gap(rotated)[0]) == set(edges) and seam_gap(rotated)[1] == d
            renamed = tuple((('atom', 19 - 7*n[1]), v) for n, v in rotated)
            assert seam_gap(renamed)[1] == d
        before = source(initial)
        f = math.sqrt(float(projected(before)) / 2)
        assert f*d*u0/d0 < math.pi/2
        radii_at_switch = {"radius": s0*d/d0, "affine": math.sin(f*d*u0/d0)/f}
        outputs = {}
        for branch, law in TABLES.items():
            merged = contact(initial, shell_for_cost=law)
            assert set(e[1:] for e, _ in merged.ring if e[0] == 'v') == set(edges)
            out = transport(merged)
            outputs[branch] = out
            after = source(out)
            tensors.append((before, after))
            src_i = source(merged)
            assert src_i == after
            record = dict(word=word, gap=d, named_seams=[[a[1],b[1]] for a,b in edges],
                          table=branch, after_Q_word=R['word'](out.ring),
                          source_tensors=[list(map(str,t)) for t in (before,src_i,after)],
                          kk_before_I_after_I_after_Q=[str(projected(t)) for t in (before,src_i,after)],
                          forecasts={})
            cases.append(record)
            for name, s in radii_at_switch.items():
                u = [cut_time(r, s, float(projected(before)), float(projected(after))) for r in radii]
                intervals = [y-x for x, y in zip(u, u[1:])]
                raw = [math.sqrt(2)*x*(recoil if i else 1) for i, x in enumerate(intervals)]
                J, K = [x/intervals[0] for x in intervals[1:]]
                record['forecasts'][name] = dict(radius=s, area_density=s*s, J=J, K=K,
                                                 raw_D_over_C=recoil*K, raw_D_over_M=K/J, raw_intervals=raw)
                if case == 2:
                    assert abs(receiver.MODEL_AREA[name]-s*s) < 1e-12
                    rec_j, rec_k = receiver.intervals(s*s)
                    assert max(abs(rec_j-J), abs(rec_k-K)) < 1e-10
                settings = dict(radii=radii, switch_radius=s, chi=chi)
                for speed in frames:
                    # Use only receiver intervals. The archived spatial seam placement
                    # in trial() is unused by the ray/receiver solution extracted here.
                    rec = trial(speed, {"before": before, branch: after}, branch, settings)
                    max_error = max(max_error, *(abs(a-b) for a, b in zip(raw, rec['tau'], strict=True)))
                    rows += 1
                flat = trial(0., {"before": before, branch: after}, branch, settings, gravity=False)
                c, t12, t23 = flat["tau"]
                flat_error = max(flat_error, abs(t12/(c*recoil) - 1.2), abs(t23/(c*recoil) - 1.4))
        if case == 2:
            assert outputs["A"].same(outputs["B"])
    assert tensors[:2] == tensors[2:4]
    assert all(projected(b) == Fraction(3, 8) for b, _ in tensors)
    assert [projected(a) for _, a in tensors] == [Fraction(x, 32) for x in (17, 9, 17, 9, 9, 9)]
    assert max_error < 1e-10
    assert flat_error < 1e-10
    receiver.self_test()
    max_score_error = 0.
    score_count = 0
    source_11 = {'before': tensors[-1][0], 'end': tensors[-1][1]}
    score_radii = (0.45, 0.47, 0.5, 0.625, math.sqrt(receiver.MODEL_AREA['affine']), 0.75, 0.95, 1.10)
    for switch in (score_radii if profile == 'deep' else (0.45, 0.75)):
        j, k = receiver.intervals(switch**2)
        for speed in ((0., 0.5) if profile == 'deep' else (0.,)):
            rec = trial(speed, source_11, 'end', dict(radii=radii, switch_radius=switch, chi=chi))
            c, m, late = rec['tau']
            max_score_error = max(max_score_error, abs(recoil*j-m/c), abs(recoil*k-late/c), abs(k/j-late/m))
            score_count += 1
    assert max_score_error < 1e-10
    return dict(assertions={'named_gaps_and_renaming': True, 'matched_full_outputs_11': True,
                            'source_jump_at_I_and_Q_transport': True, 'matched_55_tensors': True,
                            'receiver_analytic_ode_agreement': max_error < 1e-10,
                            'flat_control': flat_error < 1e-10, 'raw_record_controls': True,
                            'area_conditioned_ratio_grid': max_score_error < 1e-10},
                cases=cases, receiver_solutions=rows, max_raw_error=max_error, max_flat_error=flat_error,
                dependencies={'numpy': numpy.__version__, 'scipy': scipy.__version__},
                scorer_solutions=score_count, max_score_error=max_score_error, physical_observations_processed=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.profile), ensure_ascii=False, indent=2))
