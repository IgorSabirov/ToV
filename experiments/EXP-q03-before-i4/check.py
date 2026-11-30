"""Cross the first-channel bit before the native split; measure every subsequent observable."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
ARC = runpy.run_path(str(ROOT/'experiments/EXP-q03-crossed-arc/check.py'))
BIT, M, REF = ARC['BIT'], ARC['M'], ARC['REF']
CENTER = ARC['CENTER']
EPS = M['PULSE']['EPS']
ARCHIVE = json.loads((ROOT/'closure/inputs/marked_circle_crossed_arc.json').read_bytes())


def local_layout(state):
    words = dict(state)
    return {M['display'](u):words[u] for u in (CENTER,ARC['LEFT_CHILD'],ARC['RIGHT_CHILD']) if u in words}


def fork_at_q3(free, marks):
    state = free[0]
    for tick in (1,2,3):
        middle = REF['interact'](state,EPS)
        state = REF['transport'](middle,2)
        if tick == 2:
            state, got = M['contact'](state,marks,(M['A'],M['B']),(True,True),False)
            assert got == [0,0]
        assert REF['equal'](state,free[tick])
    # Q takes the b registers of the first frame and the a registers of its successor.
    (u,s,v,t), = [(u,s,v,t) for (u,s),(v,t) in zip(middle,middle[1:]+middle[:1],strict=True)
                  if M['PULSE']['frame'](u,v)==CENTER]
    assert (s & 10 | t & 5) == dict(state)[CENTER]
    return state,dict(b_source=M['display'](u),b_source_word=s,b1=s & 2,
                      a_source=M['display'](v),a_source_word=t,a1=t & 1)


def branch(frozen, marks, word):
    initial = dict(frozen)[CENTER]
    prepared = tuple((u,word if u == CENTER else s) for u,s in frozen)
    assert initial in (2,3) and word in (2,3)
    assert [u for u,_ in prepared] == [u for u,_ in frozen]
    diffs = [(M['display'](u),a,b) for (u,a),(_,b) in zip(frozen,prepared,strict=True) if a!=b]
    assert diffs == ([('21',initial,word)] if initial!=word else [])
    counts = [sum(bool(s & bit) for _,s in prepared)-sum(bool(s & bit) for _,s in frozen)
              for bit in (1,2,4,8)]
    assert counts == [word-initial,0,0,0] and M['hosts'](prepared,marks)==M['hosts'](frozen,marks)
    middle = REF['interact'](prepared,EPS)
    q4 = REF['transport'](middle,2)
    assert REF['equal'](q4,REF['forward'](prepared,EPS))
    assert REF['equal'](REF['backward'](q4,EPS),prepared)
    state, got4 = M['contact'](q4,marks,(M['A'],M['B']),(True,True),False)
    path = BIT['arc'](q4,marks)
    collision = BIT['first_collision'](state,marks)
    shots, readings = [], []
    balance = 0
    for start,command in ((4,'both'),(8,'left')):
        after, flux = BIT['FLUX']['measured_period'](state,marks,start,command)
        port_after, ports = M['period'](state,marks,start,command)
        assert REF['equal'](after,port_after)
        shots.append(ports['emitted'])
        balance += flux['checks']
        for p,f in zip(ports['reads'],flux['reads'],strict=True):
            assert p['stock']==f['stock']
            readings.append(dict(tick=p['tick'],absorbed=p['absorbed'],stock=f['stock'],boundary_counts=f['Q']))
        state=after
    assert shots==[[1,1],[1,0]] and balance==22
    return dict(word=word,changes=diffs,channel_count_change=counts,prepared_digest=M['digest'](prepared),
                i4=local_layout(middle),q4_digest=M['digest'](q4),q4_path=path,q4_edges=len(path)-1,
                q4_ring_size=len(q4),q4_absorptions=got4,emitted=shots,reads=readings,balance_checks=balance,
                final_digest=M['digest'](state),first_collision=collision)


def run(profile):
    cases,checks = {},{}
    for prep in BIT['SWEEP']['DESIGN']['placements']:
        name = prep['name']
        if name not in BIT['PLACEMENTS']:
            continue
        free,paths = M['PREVIOUS']['reference'](prep)
        path = paths['intact']
        marks = tuple(M['anchor'](u,Fraction(a)) for u,a in zip((path[0],path[-1]),
                      BIT['SWEEP']['DESIGN']['baseline_address'],strict=True))
        frozen,feed = fork_at_q3(free,marks)
        fingerprint = M['digest'](frozen)
        native_word = dict(frozen)[CENTER]
        assert native_word == (2 if name=='reference' else 3)
        rows = {}
        for arm,value in [('control',native_word),('crossed',native_word^1)]:
            result = branch(frozen,marks,value)
            if profile=='deep':
                k=len(frozen)//2
                checks[f'{name}/{arm}/rotation'] = branch(frozen[k:]+frozen[:k],marks,value) == result
            rows[arm]=result
        checks[name+'/frozen'] = M['digest'](frozen)==fingerprint==rows['control']['prepared_digest']
        old=ARCHIVE['cases'][name]
        expected=old['branches'][str(old['native_word'])][str(old['native_edges'])]
        checks[name+'/archive'] = (rows['control']['q4_digest']==old['snapshot']
                                   and rows['control']['q4_path']==expected['path_at_4']
                                   and rows['control']['reads']==expected['reads'])
        cases[name]=dict(split_sites=prep['starts'],snapshot3=fingerprint,q3_sources=feed,branches=rows)
    comparisons={}
    for name,other in (BIT['PLACEMENTS'],BIT['PLACEMENTS'][::-1]):
        target=cases[other]['branches']['control']
        trial=cases[name]['branches']['crossed']
        comparisons[name]=dict(i4=trial['i4']==target['i4'],
             named_arc=[v for v,s in trial['q4_path']]==[v for v,s in target['q4_path']],
             edge_count=trial['q4_edges']==target['q4_edges'],
             absorptions=[(r['tick'],r['absorbed']) for r in trial['reads']]==[(r['tick'],r['absorbed']) for r in target['reads']],
             stocks=[r['stock'] for r in trial['reads']]==[r['stock'] for r in target['reads']])
    return dict(profile=profile,cases=cases,comparisons=comparisons,
                full_exchange=all(all(row.values()) for row in comparisons.values()),assertions=checks)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    report=run(parser.parse_args().profile)
    print(json.dumps(report,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
