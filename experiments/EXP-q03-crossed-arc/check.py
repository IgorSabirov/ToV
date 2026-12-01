"""Exchange the two native local geometries at 4F while preserving all material words."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
BIT = runpy.run_path(str(ROOT/'experiments/EXP-q03-crossed-a1/check.py'))
M, REF = BIT['M'], BIT['REF']
OLD = json.loads((ROOT/'closure/inputs/marked_circle_crossed_a1.json').read_bytes())
CENTER = ('atom',21)
LEFT_CHILD, RIGHT_CHILD = REF['left'](CENTER), REF['right'](CENTER)


def arc_names(bonds):
    frames = [('atom',20),CENTER,('atom',22)] if bonds == 1 else [
        ('atom',20),LEFT_CHILD,RIGHT_CHILD,('atom',22)]
    return [M['PULSE']['frame'](a,b) for a,b in zip(frames,frames[1:])]


def aligned(state, marks):
    left, right = M['hosts'](state,marks)
    order = [u for u,_ in state]
    i = order.index(left)
    ring = state[i:]+state[:i]
    stop = (order.index(right)-i) % len(order)+1
    return ring[:stop],ring[stop:]


def transplant(state, marks, bonds):
    path, outside = aligned(state,marks)
    old, words = zip(*path,strict=True)
    assert len(old) in (2,3) and list(old) == arc_names(len(old)-1)
    assert not any(words[1:-1])
    names = arc_names(bonds)
    assert REF['left'](old[0]) == REF['left'](names[0])
    assert REF['right'](old[-1]) == REF['right'](names[-1])
    patch = tuple(zip(names,(words[0],*([0]*(bonds-1)),words[-1]),strict=True))
    out = patch+outside
    assert len(dict(out)) == len(out)
    assert aligned(out,marks) == (patch,outside)
    for mask in (1,2,4,8):
        assert sum(bool(s & mask) for _,s in state) == sum(bool(s & mask) for _,s in out)
    assert M['inventory'](state,marks)[:2] == M['inventory'](out,marks)[:2]
    return out


def passive_history(free):
    log = []
    tracked = (CENTER,LEFT_CHILD,RIGHT_CHILD)
    for t in range(1,5):
        before = free[t-1]
        after_i = REF['interact'](before,M['PULSE']['EPS'])
        assert REF['equal'](REF['transport'](after_i,2),free[t])
        def words(state):
            sites = dict(state)
            return {M['display'](u):sites[u] for u in tracked if u in sites}
        log.append(dict(tick=t,before_I=words(before),after_I=words(after_i),after_Q=words(free[t])))
    return log


def inner_words(branch, halfstep):
    return [s for _,s in branch['first_collision'][halfstep][1:-1]]


def run(profile):
    cases, checks = {}, {}
    for prep in BIT['SWEEP']['DESIGN']['placements']:
        name = prep['name']
        if name not in BIT['PLACEMENTS']:
            continue
        free, paths = M['PREVIOUS']['reference'](prep)
        u,v = paths['intact'][0],paths['intact'][-1]
        marks = tuple(M['anchor'](n,Fraction(a)) for n,a in zip((u,v),BIT['SWEEP']['DESIGN']['baseline_address'],strict=True))
        frozen, _ = BIT['FLUX']['measured_period'](free[0],marks,0,'none')
        assert REF['equal'](frozen,free[4])
        native, exterior = aligned(frozen,marks)
        native_edges = len(native)-1
        assert native_edges == (1 if name=='reference' else 2)
        native_word = native[0][1]
        cases[name] = dict(split_sites=prep['starts'],snapshot=M['digest'](frozen),native_edges=native_edges,
                           native_word=native_word,exterior_vertices=len(exterior),history=passive_history(free),branches={})
        for bit in ([native_word] if profile=='fast' else [0,1]):
            source, word_edit = BIT['make_copy'](frozen,marks,bit)
            by_geometry = {}
            for bonds in (1,2):
                prepared = transplant(source,marks,bonds)
                recovered = transplant(prepared,marks,native_edges)
                assert REF['equal'](source,recovered)
                result = BIT['replay'](prepared,marks,bit)
                assert result['changed'] == []
                if bonds == native_edges:
                    archived = OLD['witness'][name]['branches']['control' if bit == native_word else 'crossed']
                    checks[f'{name}/{bit}/archive'] = dict(result,changed=word_edit) == archived
                result['ring_size'] = len(prepared)
                by_geometry[str(bonds)] = result
            cases[name]['branches'][str(bit)] = by_geometry

    signatures, events = {}, {}
    for name,case in cases.items():
        for bit,branches in case['branches'].items():
            for bonds,branch in branches.items():
                target_name = 'reference' if bonds=='1' else 'near_right'
                expected = OLD['witness'][target_name]['branches']['control']
                signatures[f'{name}/{bit}/{bonds}'] = (
                    BIT['signature'](branch)==BIT['signature'](expected)
                    and [r['stock'] for r in branch['reads']]==[r['stock'] for r in expected['reads']])
                events[f'{name}/{bit}/{bonds}'] = all(inner_words(branch,t)==inner_words(expected,t)
                                                       for t in ('Q5','I6','Q6'))
    checks['all_branches'] = len(signatures) == (4 if profile=='fast' else 8)
    return dict(profile=profile,cases=cases,absorption_and_stock_match_by_geometry=signatures,
                collision_matches_by_geometry=events,exchange_in_both_directions=all(signatures.values()),assertions=checks)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    out=run(parser.parse_args().profile)
    print(json.dumps(out,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(out['assertions'].values()) else 1)
