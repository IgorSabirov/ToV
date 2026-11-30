"""Can native table A leave the right gate decision on its two original neighbours?"""
import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
import sys

import numpy
import scipy

EXPS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXPS / name) for name in (
    'EXP-q10-veto-lineage', 'EXP-q10-veto-arrival', 'EXP-q10-local-arrival')]
from native import ROOTS, native, prep
from journal import Journal
from ordered import ordered_step
from arrival import owners_at_I, owners_at_Q

MODES = ('free', 'free_reset', 'held', 'held_reset')
TAGS = ('prev', 'next', 'R', 'L')
HORIZON = 32


class Archive:
    def __init__(self):
        self.names = Journal()
        self.states = []
        self.state_ids = {}

    def cut(self, state, ports):
        cycle = [(self.names.ref(n), w) for n, w in state.ring]
        start = min(range(len(cycle)), key=lambda i:cycle[i][0])
        carriers = tuple(sorted((self.names.ref(n), e, j) for n, (e,j) in state.carriers.items()))
        snapshot = (tuple(cycle[start:]+cycle[:start]), carriers)
        if snapshot not in self.state_ids:
            self.state_ids[snapshot] = len(self.states)
            self.states.append(snapshot)
        return (self.state_ids[snapshot], *(self.names.ref(ports[k][0]) for k in TAGS))

    def read(self, cut, port):
        state, *owners = cut
        cycle, carriers = self.states[state]
        n = owners[TAGS.index(port)]
        register = next(((e,j) for node,e,j in carriers if node==n), None)
        return dict(cycle)[n], register


def move(ports, mapping):
    return {tag:mapping[port] for tag,port in ports.items()}


def reset_at(state, node):
    old_word = dict(state.ring)[node]
    e, j = state.carriers[node]
    bit = int(bool(old_word & 4))
    ring = tuple((n,w & ~4 if n==node else w) for n,w in state.ring)
    result = native.State(ring, {**state.carriers, node:(e,0)})
    energy, momentum = state.totals()
    if result.totals() != (energy-bit, momentum-bit-j):
        raise ValueError('Wrong source-reset budget')
    return result


def trajectory(case, mode, order, archive, horizon):
    left,right,jl,jr = case
    state = prep['prepare'](prep['decorate'](left,right), [(3,jl),(3,jr)])
    ports = {'prev':(('atom',4),1), 'next':(('atom',0),1),
             'L':(ROOTS['L'],2), 'R':(ROOTS['R'],2)}
    candidate = [4,jr+1+2*int(right==5)]
    target = int(candidate[0] > abs(candidate[1]))
    initial = archive.cut(state, ports)
    cuts = []
    for t in range(horizon):
        sides = {k:ports[k][0] for k in ('L','R')}
        middle, after, log = ordered_step(state,sides,order,t==0 and mode.startswith('held'))
        if middle.totals()!=state.totals():
            raise ValueError('I changed total energy or momentum')
        ports = move(ports, owners_at_I(state,middle))
        if t==0:
            gates = [g for block in log for g in block['gates']]
            right_gate = next((g for g in gates if g['side']=='R'), None)
            if right_gate and (right_gate['candidate']!=candidate or right_gate['eligible']!=target):
                raise ValueError('Observed right predicate differs from arithmetic')
            if order=='RL' and right_gate is None:
                raise ValueError('Missing right predicate in RL')
            joined = ports['R'][0]==ports['prev'][0]
            if joined != all(g['used'] for g in gates):
                raise ValueError('Named execution and recorded gates disagree')
            pre_reset = archive.cut(middle,ports)
            if mode.endswith('reset'):
                middle = reset_at(middle,ports['R'][0])
                after = native.transport(middle)
        cuts.append(archive.cut(middle,ports))
        if after.totals()!=middle.totals():
            raise ValueError('Q changed total energy or momentum')
        ports = move(ports,owners_at_Q(middle,after))
        if t==0 and ports['prev'][0]!=ports['L'][0]:
            raise ValueError('Q0 did not bring the marked neighbour to the original receiver')
        cuts.append(archive.cut(after,ports))
        state = after
    return dict(case=case,mode=mode,order=order,target=target,joined=joined,gates=gates,
                initial=initial,pre_reset=pre_reset,cuts=cuts)


def local(archive, cut):
    return tuple(archive.read(cut,tag) for tag in ('prev','next'))


def dual(obs,g):
    return tuple(int(bool(w&4)) for w,_ in obs)==(g,1-g)


def summarize(rows, archive):
    goals = [r['target'] for r in rows]
    histories = [() for r in rows]
    counts = []
    complete_history = None
    pre_dual = occupancy = 0
    for i,r in enumerate(rows):
        loc = local(archive,r['pre_reset'])
        histories[i] = (loc,)
        pre_dual += dual(loc,r['target'])
        seen = bool(loc[0][0]&2)
        if seen!=r['joined']:
            raise ValueError('Local b1 differs from the named merge')
        occupancy += seen==r['target']
    if all(len({g for h,g in zip(histories,goals) if h==p})==1 for p in set(histories)):
        complete_history = 'I0_pre_reset'
    for h in range(len(rows[0]['cuts'])):
        classes = {}
        matches = 0
        for i,r in enumerate(rows):
            obs = local(archive,r['cuts'][h])
            matches += dual(obs,r['target'])
            histories[i] += (obs,)
            classes.setdefault(histories[i],set()).add(goals[i])
        counts.append(matches)
        if complete_history is None and all(len(group)==1 for group in classes.values()):
            complete_history = h
    # Compare all data needed to continue, including marked owners and prior detector memory.
    witness = None
    collisions = 0
    for i,p in enumerate(rows):
        for q in rows[i+1:]:
            pl,pr,pjl,pjr = p['case']
            ql,qr,qjl,qjr = q['case']
            if (pl,pjl)!=(ql,qjl) or p['target']==q['target']:
                continue
            if p['cuts'][0]!=q['cuts'][0]:
                continue
            if any(local(archive,p[stage])!=local(archive,q[stage]) for stage in ('initial','pre_reset')):
                continue
            if p['cuts']!=q['cuts']:
                raise ValueError('Identical marked states diverged')
            collisions += 1
            priority = (pr!=qr, pl!=5, pr!=5, {pjr,qjr}!={0,1})
            if witness is None or priority<witness[0]:
                witness = priority,dict(cases=[p['case'],q['case']], common_cut=p['cuts'][0])
    return dict(n=len(rows),positive=sum(goals),joined=sum(r['joined'] for r in rows),
                dual_pre_reset=pre_dual,dual_at_I0=counts[0],dual_at_Q0=counts[1],
                max_dual=max(counts),first_max=counts.index(max(counts)),
                first_full=next((h for h,k in enumerate(counts) if k==len(rows)),None),
                occupancy_on_I0=occupancy,
                left_a2_on_Q0=sum(bool(archive.read(r['cuts'][1],'L')[0]&4)==r['target'] for r in rows),
                first_unambiguous_history=complete_history,dual_counts=counts,
                opposite_pairs_same_marked_state=collisions,witness=witness[1] if witness else None)


def decision_score(rows, archive):
    counts = dict(trials=len(rows), same_execution=0, same_right_gate=0,
                  admitted_left=0, matches_right_if_left_admits=0, mistaken_cases=[])
    for r in rows:
        left, right, jl, jr = r['case']
        gl = abs(jl+1+2*int(left==5))<4
        gr = abs(jr+1+2*int(right==5))<4
        execution = int(gl and gr)
        words = [local(archive,cut) for cut in (r['pre_reset'],r['cuts'][0])]
        predicted_pair = (1-execution,0)
        receiver = archive.read(r['cuts'][1],'L')[0]
        decoded = int(not (receiver&4))
        matches = [tuple(int(bool(w&4)) for w,_ in pair)==predicted_pair
                   and bool(pair[0][0]&2)==execution for pair in words]
        counts['same_execution'] += all(matches) and decoded==execution==r['joined']
        counts['same_right_gate'] += decoded==gr
        counts['admitted_left'] += gl
        counts['matches_right_if_left_admits'] += gl and decoded==gr
        if decoded!=gr:
            counts['mistaken_cases'].append(r['case'])
    return counts


def main(profile, trace):
    archive = Archive()
    runs = []
    horizon = HORIZON if profile=='deep' else 4
    skipped = {m:dict(LR=0,RL=0) for m in MODES}
    for case in product((1,5),(1,5),(0,2),range(-2,3)):
        for mode in MODES:
            a,b = [trajectory(case,mode,o,archive,horizon) for o in ('LR','RL')]
            for key in ('initial','target','joined','pre_reset','cuts'):
                if a[key]!=b[key]:
                    raise ValueError('Schedules disagree at '+key)
            for r in (a,b):
                skipped[mode][r['order']] += all(g['side']!='R' for g in r['gates'])
            runs.extend((a,b))
    summary = {}
    for mode in MODES:
        family = [r for r in runs if r['order']=='RL' and r['mode']==mode]
        summary[mode] = {k:summarize(rows,archive) for k,rows in
                         [('jL0',[r for r in family if r['case'][2]==0]),('all',family)]}
    validation = []
    for case in product((1,5),(1,5),(-2,-1,1),range(-2,3)):
        for mode in ('free','free_reset'):
            a,b = [trajectory(case,mode,o,archive,1) for o in ('LR','RL')]
            if any(a[k]!=b[k] for k in ('target','joined','initial','pre_reset','cuts')):
                raise ValueError('Validation schedules disagree')
            validation.extend((a,b))
    scores = {}
    for mode in ('free','free_reset'):
        for order in ('LR','RL'):
            for cohort,group in [('first40',runs),('next60',validation)]:
                rows = [r for r in group if r['mode']==mode and r['order']==order]
                scores[mode+'_'+order+'_'+cohort] = decision_score(rows,archive)
    forecast = all(v['same_execution']==v['trials'] and
                   v['same_right_gate']==(52 if k.endswith('next60') else 32)
                   for k,v in scores.items())
    payload = json.dumps(dict(format=1,tags=TAGS,names=archive.names.names,states=archive.states,
                              trajectories=runs,validation=validation),sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    print(json.dumps(dict(assertions=dict(schedules=True,conservation=True,marked_owners=True,
                                          coverage=len(runs)==320 and len(validation)==240),
                          profile=profile,periods=horizon,trajectories=len(runs),summary=summary,
                          skipped_right_gate=skipped,validation_trajectories=len(validation),
                          decision_scores=scores, forecast_met=forecast,trace_sha256=sha256(payload).hexdigest(),
                          dependencies=dict(numpy=numpy.__version__,scipy=scipy.__version__)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    main(args.profile,args.trace)
