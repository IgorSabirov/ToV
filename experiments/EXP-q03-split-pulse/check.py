"""Track one extra channel-2 bit against a pulse-free, fully evolving R130 ring."""
import argparse
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
REF = runpy.run_path(str(ROOT / 'experiments/EXP-r130-crosscheck/r130_reference.py'))
PREPS = json.loads((ROOT / 'experiments/EXP-q03-split-conductance/forecast.json').read_text())
EPS = (1, -1)
SITE = 19


def forward(state):
    return REF['forward'](state, EPS)


def inject(state, source, bit):
    if dict(state)[source] & bit:
        raise ValueError('Pulse slot already occupied')
    return tuple((v, s | bit if v == source else s) for v, s in state)


def frame(u, v):
    return REF['join'](REF['right'](u), REF['left'](v))


def prepare(placement):
    words = [0] * 24
    words[0], words[8] = 2, 8
    for i in placement['starts']:
        words[i] = 3
    return REF['named'](words)


def single_extra_bit(background, trial, bit):
    base, shot = dict(background), dict(trial)
    base_edges = REF['canonical'](background)[1]
    if (len(base) != len(background) or len(shot) != len(trial)
            or base.keys() != shot.keys() or base_edges != REF['canonical'](trial)[1]):
        raise ValueError('Pulse changed the named ring')
    changes = [v for v in base if base[v] != shot[v]]
    if len(changes) != 1:
        raise ValueError('Expected one changed register')
    v, = changes
    if base[v] & bit or shot[v] != base[v] | bit:
        raise ValueError('Background material changed')
    return v


def track(final, source, target, bit):
    background, trial = final, inject(final, source, bit)
    if source == target:
        raise ValueError('Coincident endpoints')
    observations = []
    for tick in range(1, 5):
        background, trial = forward(background), forward(trial)
        where = single_extra_bit(background, trial, bit)
        if tick % 2 == 0:
            if target not in dict(background):
                raise ValueError('Missing detector at readout')
            observations.append(where == target)
    return observations


def run(placement):
    initial = prepare(placement)
    final = forward(initial)
    u, v, w, following = (initial[i][0] for i in range(SITE, SITE + 4))
    left, right = REF['left'](u), REF['right'](u)
    start, middle, end, neighbour = frame(left, right), frame(right, v), frame(v, w), frame(w, following)
    names = [n for n, _ in final]
    first = names.index(start)
    named_path = [names[(first+k) % len(names)] for k in range(4)]
    early = []
    for bit in (4, 8):
        with_probe = inject(initial, u, bit)
        birth = REF['interact'](with_probe, EPS)
        early.append(dict(bit=bit, size_after_F=len(forward(with_probe)),
                          unsplit_parent=u in dict(birth),
                          daughters_present=[left in dict(birth), right in dict(birth)]))
    rows = []
    for label, a, b in [('split', start, end), ('intact', end, neighbour)]:
        for orientation, origin, target, toward in [('forward', a, b, 8), ('reverse', b, a, 4)]:
            for bit in (4, 8):
                hit = track(final, origin, target, bit)
                rows.append(dict(path=label, direction=orientation, bit=bit,
                                 launched_toward=bit == toward, detected_at_2F_4F=hit))
    assertions = {
        'birth_without_probe': len(final) == 27 and named_path == [start, middle, end, neighbour],
        'both_early_probes_suppress_the_same_split': all(
            e['size_after_F'] == 26 and e['unsplit_parent'] and not any(e['daughters_present']) for e in early),
        'intact_and_split_timing_with_wrong_way_controls': all(
            r['detected_at_2F_4F'] == [r['launched_toward'] and r['path'] == 'intact',
                                       r['launched_toward'] and r['path'] == 'split'] for r in rows)}
    return dict(placement=placement['name'], N0=len(initial), N_after_F=len(final), parent=SITE,
                early=early, delayed=rows, assertions=assertions)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=['fast', 'deep'])
    profile = parser.parse_args().profile
    placements = PREPS['placements'] if profile == 'deep' else PREPS['placements'][:1]
    measurements = [run(p) for p in placements]
    assertions = {r['placement']+'/'+k: v for r in measurements for k, v in r['assertions'].items()}
    print(json.dumps(dict(profile=profile, rows=measurements, assertions=assertions), indent=2))
    raise SystemExit(0 if all(assertions.values()) else 1)
