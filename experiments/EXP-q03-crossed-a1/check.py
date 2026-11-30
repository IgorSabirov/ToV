"""Intervene on exactly one bit in each recorded four-step snapshot and replay the same commands."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
SWEEP = runpy.run_path(str(ROOT/'experiments/EXP-q03-address-duration/check.py'))
M = SWEEP['M']
REF = M['REF']
FLUX = SWEEP['FLUX']
PRIOR = json.loads((ROOT/'closure/inputs/marked_circle_address_duration.json').read_bytes())
PLACEMENTS = ('reference','near_right')


def arc(state, marks):
    left, right = M['hosts'](state,marks)
    order = [u for u,_ in state]
    start = order.index(left)
    size = (order.index(right)-start) % len(order)+1
    return [[M['display'](u),s] for u,s in (state[(start+k) % len(state)] for k in range(size))]


def make_copy(snapshot, marks, new_word):
    left, right = M['hosts'](snapshot,marks)
    original = dict(snapshot)[left]
    assert left != right and original in (0,1) and new_word in (0,1)
    state = tuple((u,new_word if u == left else word) for u,word in snapshot)
    changed = [[M['display'](u),before,after] for (u,before),(v,after) in zip(snapshot,state,strict=True)
               if before != after]
    assert tuple(u for u,_ in snapshot) == tuple(u for u,_ in state)
    assert changed == ([[M['display'](left),original,new_word]] if new_word != original else [])
    assert M['hosts'](state,marks) == (left,right)
    assert M['inventory'](snapshot,marks) == M['inventory'](state,marks)
    return state, changed


def first_collision(state, marks):
    state, issued = M['contact'](state,marks,(M['B'],M['A']),(True,True),True)
    assert issued == [1,1]
    steps = {'after_emission':arc(state,marks)}
    for tick in (5,6):
        state = REF['interact'](state,M['PULSE']['EPS'])
        steps[f'I{tick}'] = arc(state,marks)
        state = REF['transport'](state,2)
        steps[f'Q{tick}'] = arc(state,marks)
    return steps


def replay(snapshot, marks, new_word):
    state, changed = make_copy(snapshot,marks,new_word)
    start_digest = M['digest'](state)
    path = arc(state,marks)
    collision = first_collision(state,marks)
    reads, issued, balances = [], [], 0
    for start,command in ((4,'both'),(8,'left')):
        after, flux = FLUX['measured_period'](state,marks,start,command)
        port_after, port = M['period'](state,marks,start,command)
        assert REF['equal'](after,port_after)
        issued.append(port['emitted'])
        balances += flux['checks']
        for pp,ff in zip(port['reads'],flux['reads'],strict=True):
            assert pp['stock'] == ff['stock']
            reads.append(dict(tick=pp['tick'],absorbed=pp['absorbed'],stock=ff['stock'],boundary_counts=ff['Q']))
        state = after
    assert issued == [[1,1],[1,0]] and balances == 22
    return dict(start_digest=start_digest,changed=changed,path_at_4=path,first_collision=collision,emitted=issued,
                reads=reads,end_digest=M['digest'](state),balance_checks=balances)


def signature(row):
    return dict(absorptions=[r['absorbed'] for r in row['reads']],stock12=row['reads'][-1]['stock'])


def run(profile):
    rows, checks = {}, {}
    for placement in SWEEP['DESIGN']['placements']:
        name = placement['name']
        if name not in PLACEMENTS:
            continue
        free, paths = M['PREVIOUS']['reference'](placement)
        left, right = paths['intact'][0], paths['intact'][-1]
        marks = tuple(M['anchor'](u,Fraction(x)) for u,x in zip((left,right),SWEEP['DESIGN']['baseline_address'],strict=True))
        snapshot, _ = FLUX['measured_period'](free[0],marks,0,'none')
        assert REF['equal'](snapshot,free[4])
        fingerprint = M['digest'](snapshot)
        words = [dict(snapshot)[u] for u in M['hosts'](snapshot,marks)]
        assert words == ([0,2] if name == 'reference' else [1,2])
        branches = {}
        for branch,value in [('control',words[0]),('crossed',words[0]^1)]:
            result = replay(snapshot,marks,value)
            if profile == 'deep':
                shift = len(snapshot)//2
                rotated = snapshot[shift:]+snapshot[:shift]
                checks[name+'/'+branch+'/rotation'] = replay(rotated,marks,value) == result
            branches[branch] = result
        control = branches['control']
        old, = [row for row in PRIOR['post_hoc_trace'] if row['placement']==name]
        periods = old['periods'][1:]
        checks[name+'/control'] = (
            signature(control)['absorptions'] == [pair for p in periods for pair in p['absorptions']]
            and [control['reads'][i]['stock'] for i in (1,3)] == [p['stock'] for p in periods])
        checks[name+'/frozen_snapshot'] = M['digest'](snapshot) == fingerprint == control['start_digest']
        rows[name] = dict(split_sites=placement['starts'],words_at_4=words,branches=branches)
    comparisons = {}
    for name,other in (PLACEMENTS,PLACEMENTS[::-1]):
        crossed = signature(rows[name]['branches']['crossed'])
        target = signature(rows[other]['branches']['control'])
        comparisons[name] = dict(schedule_matches_target=crossed['absorptions']==target['absorptions'],
                                 stock_matches_target=crossed['stock12']==target['stock12'],
                                 same_as_own_control=crossed==signature(rows[name]['branches']['control']))
    exchange = all(v['schedule_matches_target'] and v['stock_matches_target'] for v in comparisons.values())
    return dict(profile=profile,rows=rows,comparisons=comparisons,both_branches_exchange=exchange,assertions=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    report = run(parser.parse_args().profile)
    print(json.dumps(report,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
