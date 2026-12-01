"""Trace first-channel carriers through native rewrites, then cross one source before or after the first I."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
LOCAL = runpy.run_path(str(ROOT/'experiments/EXP-q03-before-i4/check.py'))
M, BIT, REF = LOCAL['M'], LOCAL['BIT'], LOCAL['REF']
EPS, CENTER = LOCAL['EPS'], LOCAL['CENTER']
SOURCE = ('atom',23)
ARCHIVE = json.loads((ROOT/'closure/inputs/marked_circle_before_i4.json').read_bytes())


def live_slots(state):
    return {(u,bit) for u,s in state for bit in (1,2) if s & bit}


def apply_i(state, labels):
    out = REF['interact'](state,EPS)
    moved = {}
    for i,(u,s) in enumerate(state):
        prev,p = state[i-1]
        nxt,n = state[(i+1)%len(state)]
        for bit in (1,2):
            if not s & bit:
                continue
            if s==3:
                v = REF['left'](u) if bit==1 else REF['right'](u)
            elif (s,n)==(1,2):
                v=REF['join'](u,nxt)
            elif (p,s)==(1,2):
                v=REF['join'](prev,u)
            else:
                v=u
            moved[v,bit]=labels[u,bit]
    assert len(moved)==len(labels) and set(moved)==live_slots(out)
    return out,moved


def apply_q(state, labels):
    out = REF['transport'](state,2)
    moved = {}
    for (u,_),(v,_) in zip(state,state[1:]+state[:1],strict=True):
        dest = M['PULSE']['frame'](u,v)
        for source,bit in ((u,2),(v,1)):
            if (source,bit) in labels:
                moved[dest,bit]=labels[source,bit]
    assert len(moved)==len(labels) and set(moved)==live_slots(out)
    return out,moved


def flip(state, labels, u):
    before = dict(state)[u]
    new = tuple((v,s^1 if v==u else s) for v,s in state)
    assert tuple(v for v,s in new)==tuple(v for v,s in state)
    assert [(v,a^b) for (v,a),(_,b) in zip(state,new,strict=True) if a!=b]==[(u,1)]
    changed=dict(labels)
    if before & 1:
        del changed[u,1]
    else:
        changed[u,1]='source write'
    assert set(changed)==live_slots(new)
    return new,changed,dict(site=M['display'](u),before=before,after=before^1)


def observe(state, labels):
    return {f'{tag}/{bit}':M['display'](u) for (u,bit),tag in labels.items()
            if tag in ('19','23','source write')}


def execute(initial, marks, arm):
    state = initial
    labels = {(u,b):M['display'](u) for u,b in live_slots(state)}
    edit = None
    if arm=='initial':
        state,labels,edit = flip(state,labels,SOURCE)
    trace={'initial':observe(state,labels)}
    for tick in range(4):
        state,labels = apply_i(state,labels)
        if tick==0:
            order=[u for u,_ in state]
            after22=order[(order.index(('atom',22))+1)%len(order)]
            prepared_geometry = dict(ring_size=len(state),after22=M['display'](after22),
                                     source_intact=SOURCE in order,
                                     source_children=[REF['left'](SOURCE) in order,REF['right'](SOURCE) in order],
                                     joined_with_zero=REF['join'](SOURCE,('atom',0)) in order)
            if arm=='after_initial_I':
                state,labels,edit=flip(state,labels,after22)
        trace['Iprep' if tick==0 else f'I{tick}']=observe(state,labels)
        state,labels=apply_q(state,labels)
        trace['Qprep' if tick==0 else f'Q{tick}']=observe(state,labels)
        if tick==2:
            state, got=M['contact'](state,marks,(M['A'],M['B']),(True,True),False)
            assert got==[0,0] and set(labels)==live_slots(state)
    word=dict(state).get(CENTER)
    q3_digest=M['digest'](state)
    parents={k:labels.get((CENTER,b)) for k,b in [('a1',1),('b1',2)]}
    middle=REF['interact'](state,EPS)
    state=REF['transport'](middle,2)
    path=BIT['arc'](state,marks)
    q4_digest=M['digest'](state)
    state,got4=M['contact'](state,marks,(M['A'],M['B']),(True,True),False)
    readings,emitted,cut_log=[],[],[]
    for start,cmd in ((4,'both'),(8,'left')):
        flux=BIT['FLUX']
        cuts=flux['CUTS']
        try:
            out,full=flux['measured_period'](state,marks,start,cmd,cuts)
        except ValueError as err:
            if str(err)!='Reference cut entered the measured interval':
                raise
            cuts=((6,Fraction(1,3)),(12,Fraction(1,3)))
            out,full=flux['measured_period'](state,marks,start,cmd,cuts)
        cut_log.append(dict(start=start,atoms=[i for i,_ in cuts],checks=full['checks']))
        replay,port=M['period'](state,marks,start,cmd)
        assert REF['equal'](out,replay) and full['checks']==11
        emitted.append(port['emitted'])
        for a,b in zip(port['reads'],full['reads'],strict=True):
            assert a['stock']==b['stock']
            readings.append(dict(tick=a['tick'],absorbed=a['absorbed'],stock=b['stock'],boundary_counts=b['Q']))
        state=out
    assert emitted==[[1,1],[1,0]]
    return dict(edit=edit,initial_I=prepared_geometry,trace=trace,q3_word=word,q3_parents=parents,
                q3_digest=q3_digest,i4=LOCAL['local_layout'](middle),q4_digest=q4_digest,
                q4_path=path,q4_edges=len(path)-1,q4_absorptions=got4,emitted=emitted,reads=readings,flux_audit=cut_log,
                final_digest=M['digest'](state))


def run(profile):
    cases,checks={},{}
    for prep in BIT['SWEEP']['DESIGN']['placements']:
        name=prep['name']
        if name not in BIT['PLACEMENTS']:
            continue
        raw=M['PULSE']['prepare'](prep)
        _,paths=M['PREVIOUS']['reference'](prep)
        path=paths['intact']
        marks=tuple(M['anchor'](v,Fraction(x)) for v,x in zip((path[0],path[-1]),BIT['SWEEP']['DESIGN']['baseline_address'],strict=True))
        arms=('control','initial','after_initial_I') if profile=='deep' else ('control','initial')
        outcomes={a:execute(raw,marks,a) for a in arms}
        c=outcomes['control'];old=ARCHIVE['cases'][name]['branches']['control']
        checks[name+'/archive']=(c['q3_digest']==old['prepared_digest'] and
              all(c[k]==old[k] for k in ('i4','q4_path','q4_digest','q4_absorptions','reads','final_digest')))
        cases[name]=dict(split_sites=prep['starts'],arms=outcomes)
    comparisons={}
    for name,other in (BIT['PLACEMENTS'],BIT['PLACEMENTS'][::-1]):
        target=cases[other]['arms']['control']
        comparisons[name]={}
        for arm,trial in cases[name]['arms'].items():
            if arm=='control':
                continue
            comparisons[name][arm]=dict(
                word=trial['q3_word']==target['q3_word'],native_i4=trial['i4']==target['i4'],
                named_arc=[v for v,_ in trial['q4_path']]==[v for v,_ in target['q4_path']],
                arc_words=trial['q4_path']==target['q4_path'],
                edges=trial['q4_edges']==target['q4_edges'],
                absorbed=all((a['tick'],a['absorbed'])==(b['tick'],b['absorbed'])
                             for a,b in zip(trial['reads'],target['reads'],strict=True)),
                stock=[r['stock'] for r in trial['reads']]==[r['stock'] for r in target['reads']])
    return dict(profile=profile,cases=cases,comparisons=comparisons,assertions=checks)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    report=run(parser.parse_args().profile)
    print(json.dumps(report,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
