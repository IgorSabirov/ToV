"""Move the reset by one native transport and certify the free impulse orbit."""
import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
import runpy

import numpy
import scipy

EXPS = Path(__file__).resolve().parents[1]
base = runpy.run_path(str(EXPS/'EXP-q10-native-writer/check.py'))
Archive, native, prep = (base[k] for k in ('Archive', 'native', 'prep'))
ordered_step, move, reset_at = (base[k] for k in ('ordered_step', 'move', 'reset_at'))
owners_at_I, owners_at_Q, TAGS = (base[k] for k in ('owners_at_I', 'owners_at_Q', 'TAGS'))
CASES = {'impulse_yes':(5,0), 'port_yes':(1,1), 'common_no':(5,1)}
ORDERS = ('LR','RL')
PARENT_TRACE = EXPS.parent/'results/RUN-20261130-a84832339d04/trace.json.xz'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def prepare(case):
    mask, j = CASES[case]
    state = prep['prepare'](prep['decorate'](5,mask), [(3,2),(3,j)])
    ports = {tag:(('atom',n),p) for tag,n,p in
             [('prev',4,1),('next',0,1),('R',5,2),('L',3,2)]}
    return state,ports


def half_steps(world, order):
    state,ports = world
    middle,after,log = ordered_step(state,{tag:ports[tag][0] for tag in ('L','R')},order,False)
    imarks = move(ports,owners_at_I(state,middle))
    qmarks = move(imarks,owners_at_Q(middle,after))
    require(state.totals()==middle.totals()==after.totals(),'Native balance')
    return (middle,imarks),(after,qmarks),log


def reset(world, archive):
    before,ports = world
    n = ports['R'][0]
    after = reset_at(before,n)
    words = dict(before.ring)
    expected = {**words, n:words[n]&~4}
    require(dict(after.ring)==expected and
            [k for k,w in after.ring]==[k for k,w in before.ring] and
            after.carriers=={**before.carriers,n:(before.carriers[n][0],0)},'Reset support')
    return (after,ports),dict(owner=archive.names.ref(n),before=archive.cut(before,ports),
                              after=archive.cut(after,ports),totals=[before.totals(),after.totals()])


def short_run(case, mode, order, archive):
    world = prepare(case)
    start = archive.cut(*world)
    cuts, logs, erasure = [], [], None
    for t in (0,1):
        middle,after,log = half_steps(world,order)
        if t==0 and mode=='I0':
            middle,erasure = reset(middle,archive)
            q = native.transport(middle[0])
            after = q,move(middle[1],owners_at_Q(middle[0],q))
            require(q.totals()==middle[0].totals(),'Q after reset balance')
        cuts.append(archive.cut(*middle))
        if t==0 and mode=='Q0':
            after,erasure = reset(after,archive)
        cuts.append(archive.cut(*after))
        logs.append(log)
        world = after
    g = int(case!='common_no')
    gates = [k for b in logs[0] for k in b['gates'] if k['side']=='R']
    require(([int(k['eligible']) for k in gates]==([g] if order=='RL' else [])),'Initial right read')
    word,reg = archive.read(cuts[-1],'L')
    return dict(case=case,order=order,mode=mode,start=start,cuts=cuts,gates=logs,reset=erasure,
                G=g,reader=dict(owner=cuts[-1][4],word=word,register=reg,answer=int(not word&4)))


def material(world):
    state,ports = world
    right = ports['R'][0]
    i = next(i for i,(n,_) in enumerate(state.ring) if n==right)
    return tuple((w,state.carriers.get(n),tuple(k for k in TAGS if ports[k][0]==n))
                 for n,w in state.ring[i:]+state.ring[:i])


def only_right_impulse(pair):
    (s,p),(u,q) = pair
    if p!=q or not native.R['equal'](s.ring,u.ring):
        return False
    n=p['R'][0]
    e,j=s.carriers[n]
    return u.carriers=={**s.carriers,n:(e,j+1)}


def flat_representative(world):
    # Use a different name and list origin at each site of the abstract ring.
    state,ports=world
    renamed={n:('atom',-1-i) for i,(n,_) in enumerate(state.ring)}
    ring=tuple((renamed[n],w) for n,w in state.ring)
    return (native.State(ring[1:]+ring[:1],{renamed[n]:v for n,v in state.carriers.items()}),
            {k:(renamed[n],p) for k,(n,p) in ports.items()})


def compare_parent(world,case,h,parent):
    if h>=64:
        return
    states,names,old=parent
    index,*marks=old[case]['cuts'][h]
    cycle,registers=states[index]
    ring=tuple((names[n],w) for n,w in cycle)
    state,ports=world
    require(native.R['equal'](ring,state.ring) and
            state.carriers=={names[n]:(e,j) for n,e,j in registers} and
            [ports[k][0] for k in TAGS]==[names[i] for i in marks], 'Mismatch with #82')


def parent_data():
    data=json.loads(lzma.decompress(PARENT_TRACE.read_bytes()))
    names=[]
    for tag,*args in data['names']:
        names.append(tuple([tag]+(args if tag=='atom' else [names[i] for i in args])))
    old={(r['case'][1],r['case'][3]):r for r in data['trajectories']
         if r['order']=='RL' and r['mode']=='free' and r['case'][0]==5 and r['case'][2]==2}
    return data['states'],names,old


def orbit(order, archive, parent, extra_lap):
    keys=('impulse_yes','common_no')
    worlds=[prepare(k) for k in keys]
    seen,steps,inputs={},[],[]
    cycle=None
    t=0
    while True:
        signature=tuple(material(w) for w in worlds)
        here=[archive.cut(*w) for w in worlds]
        if cycle is None and signature in seen:
            first=seen[signature]
            cycle=dict(start=first,period=t-first,first_return=t,
                       same_named_input=inputs[first]==here,
                       start_cuts=inputs[first],return_cuts=here)
        if cycle is not None and t==cycle['first_return']+extra_lap*cycle['period']:
            return dict(outcome='material_cycle',cycle=cycle,steps=steps,end=here)
        if cycle is None:
            seen[signature]=t
        inputs.append(here)
        require(only_right_impulse(worlds),'Unexpected difference before I')
        next_worlds=[]
        gates=[]
        stages=[[],[]]
        for k,world in zip(keys,worlds,strict=True):
            im,qm,log=half_steps(world,order)
            # Verify the material transition on fresh atomic names, even at the
            # return where the true genealogy gives different compound names.
            flat_i,flat_q,flat_log=half_steps(flat_representative(world),order)
            require(material(flat_i)==material(im) and material(flat_q)==material(qm)
                    and sorted(flat_log,key=lambda b:b['block'])==sorted(log,key=lambda b:b['block']),
                    'Material transition depends on names or list origin')
            for h,out,stage in [(2*t,im,stages[0]),(2*t+1,qm,stages[1])]:
                compare_parent(out,CASES[k],h,parent)
                stage.append(out)
            gates.append(log)
            next_worlds.append(qm)
        row=dict(t=t,before=here,gates=gates,
                 I=[archive.cut(*w) for w in stages[0]],Q=[archive.cut(*w) for w in stages[1]])
        steps.append(row)
        for phase,stage in zip(('I','Q'),stages,strict=True):
            if not only_right_impulse(stage):
                return dict(outcome='support_changed',t=t,phase=phase,steps=steps)
        if cycle is not None:
            require(signature==tuple(material_at_cut(archive,c) for c in inputs[t-cycle['period']]),
                    'Material replay of cycle failed')
        worlds=next_worlds
        t+=1


def material_at_cut(archive,cut):
    idx,*ports=cut
    cycle,regs=archive.states[idx]
    reg={n:(e,j) for n,e,j in regs}
    i=next(i for i,(n,w) in enumerate(cycle) if n==ports[TAGS.index('R')])
    return tuple((w,reg.get(n),tuple(k for k,owner in zip(TAGS,ports) if owner==n))
                 for n,w in cycle[i:]+cycle[:i])


def gate_log(row,world):
    return {g['side']:g for b in row['gates'][world] for g in b['gates']}


def main(profile, trace):
    archive=Archive()
    short=[short_run(k,m,o,archive) for k in CASES for m in ('free','I0','Q0') for o in ORDERS]
    index={(r['case'],r['mode'],r['order']):r for r in short}
    readings={}
    for mode in ('free','I0','Q0'):
        for k in CASES:
            a,b=[index[k,mode,o] for o in ORDERS]
            require(all(a[f]==b[f] for f in ('start','cuts','reset','reader')),'Short schedule mismatch')
        readings[mode]={k:index[k,mode,'RL']['reader'] for k in CASES}
    merged={}
    for mode in ('I0','Q0'):
        merged[mode]={}
        for k in ('port_yes','impulse_yes'):
            a,b=[index[key,mode,'RL'] for key in (k,'common_no')]
            same=a['reset']['after']==b['reset']['after']
            merged[mode][k]=same
            if same:
                first=0 if mode=='I0' else 1
                require(a['cuts'][first:]==b['cuts'][first:],'Equal marked reset states diverged')
    parent=parent_data()
    orbits={o:orbit(o,archive,parent,int(profile=='deep')) for o in ORDERS}
    a,b=[orbits[o] for o in ORDERS]
    require(a['outcome']==b['outcome'] and a.get('cycle')==b.get('cycle') and
            all(all(x[f]==y[f] for f in ('t','before','I','Q'))
                for x,y in zip(a['steps'],b['steps'],strict=True)),'Long schedule mismatch')
    first_cycle=b.get('cycle')
    period_rows=b['steps'][:first_cycle['first_return']] if first_cycle else b['steps']
    masked=[]
    for row in period_rows:
        yes,no=[gate_log(row,i) for i in range(2)]
        if 'R' in yes and 'R' in no and yes['R']['eligible']!=no['R']['eligible']:
            masked.append(dict(t=row['t'],right_candidates=[yes['R']['candidate'],no['R']['candidate']],
                               left_LR=[gate_log(a['steps'][row['t']],i).get('L') for i in range(2)]))
    payload=json.dumps(dict(format=1,tags=TAGS,names=archive.names.names,states=archive.states,
                            short=short,long=orbits),sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    forecast=(merged=={'I0':{'port_yes':True,'impulse_yes':True},'Q0':{'port_yes':False,'impulse_yes':True}}
              and [readings['Q0'][k]['answer'] for k in ('port_yes','common_no')]==[1,0])
    print(json.dumps(dict(assertions=dict(short_coverage=len(short)==18,full_schedules=True,
                                          balances=True,parent_replay=True,renaming=True),
                          profile=profile,forecast_met=forecast,short_readings=readings,
                          equal_after_reset=merged,orbit=b['outcome'],cycle=first_cycle,
                          verified_steps_per_order=len(b['steps']),masked=masked,
                          intervention_budgets={k:{m:index[k,m,'RL']['reset']['totals'] for m in ('I0','Q0')}
                                                for k in CASES},
                          trace_sha256=sha256(payload).hexdigest(),
                          dependencies=dict(numpy=numpy.__version__,scipy=scipy.__version__)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    main(args.profile,args.trace)
