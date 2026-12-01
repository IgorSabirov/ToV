"""Run coupled, unmodified and diagnostic trajectories; observer labels are passive."""
from pathlib import Path
import json
from itertools import product
import r130_reference as R
from carriers import a_through_I, b_through_I
from memory import Receiver, trap

ROOT = Path(__file__).resolve().parent
EP = (1, -1)
RING = 96


def launch(case, rotation=0, rename=0):
    w = [0] * RING
    for i, value in [(0,12),(3,8),(4,2),(5,8),(6,2)]:
        w[i] = value
    positions = {7+case['gap']*j+32*(c=='0'): j for j,c in enumerate(case['mask'])
                 if j not in case['omitted']}
    for i, label in case.get('extra_packets', []):
        assert i not in positions and w[i] == 0
        positions[i] = label
    for i in positions:
        w[i] = 1
    ring = tuple((('atom',i+rename),value) for i,value in enumerate(w))
    return (ring[rotation:]+ring[:rotation],ring[5][0],
            {ring[i][0]: label for i,label in positions.items()})


def next_ring(ring, b, tags, mid):
    where = {n:i for i,(n,_) in enumerate(mid)}
    b = b_through_I(ring, {'b':b})['b']
    tags = a_through_I(ring, tags)
    new = R.transport(mid,2)
    return new, new[where[b]][0], {new[where[n]-1][0]:j for n,j in tags.items()}


class Output:
    """A three-site R130 ring. A local exchange wires the witness to its marked B1."""
    def __init__(self):
        self.ring = tuple((('atom',10000+i),w) for i,w in enumerate((0,2,0)))
        self.b = self.ring[1][0]
        self.wire = 0

    def step(self, send):
        i = next(i for i,(n,_) in enumerate(self.ring) if n==self.b)
        name, old = self.ring[i]
        word = (old & ~1) | self.wire
        self.wire = send  # a link with one step of delay
        x = list(self.ring)
        x[i] = (name,word)
        mid = R.interact(x,EP)
        after = dict(mid)
        split = (after.get(R.left(name))==1 and after.get(R.right(name))==2
                 and name not in after)
        self.ring,self.b,_ = next_ring(x,self.b,{},mid)
        return split, name, old & 1  # previously present A1 exits on the exchange lead


def run(case, *, depth=6, backstop=1, connected=True, output_connected=True,
        rotation=0, rename=0, stop=None, two_layers=False, observe_names=False):
    ring,b,tags = launch(case,rotation,rename)
    box = Receiver(depth,two_layers=two_layers)
    box.backstop = backstop
    out = Output()
    hits, captures, splits, timeline, exits = [],[],[],[],[]
    named_frames=[]
    source_particles = len(tags)
    old_stored = [0]*depth
    for t in range((stop if stop is not None else 49+5*case['gap'])+1):
        idx = next(i for i,(n,_) in enumerate(ring) if n==b)
        word = ring[idx][1]
        assert word & 8
        assert bool(word&1)==(b in tags)
        if b in tags:
            hits.append([t,tags[b],word])
        new_word, witnesses, overflow = box.step(word if connected else 0)
        if connected:
            ring = list(ring)
            ring[idx] = (b,new_word)
            tags.pop(b,None)
        if overflow:
            exits.append(t)
        states = [c.stored for c in box.cells]
        assert states==sorted(states) and all(a<=v for a,v in zip(old_stored,states))
        assert all(c.stored+c.ready==1 for c in box.cells)
        for j,pulse in enumerate(witnesses):
            if pulse:
                captures.append([t,j]); assert states[j] and not old_stored[j]
        before = old_stored
        old_stored = states
        ring_mass = sum(bool(s&1) for n,s in ring)
        in_flight = sum(c.incoming for c in box.cells)
        assert ring_mass+sum(states)+in_flight+len(exits)==source_particles
        pulse = witnesses[0]
        split,name,_ = out.step(pulse if output_connected else 0)
        if split:
            splits.append([t,name])
        if observe_names and (t in (17,39) or pulse or split):
            named_frames.append(dict(Q=t,station=b,station_before=word,
                    station_after_exchange=new_word if connected else word,
                    previous_slots=''.join(str(v) for v in before),
                    stored=''.join(map(str,states)),emitted=pulse,terminal=name,
                    split_children=[R.left(name),R.right(name)] if split else []))
        if pulse or t in (17,39) or (hits and hits[-1][0]==t):
            timeline.append(dict(Q=t,slots=''.join(map(str,states)),flight=in_flight,out=pulse))
        mid = R.interact(ring,EP)
        ring,b,tags = next_ring(ring,b,tags,mid)
    return dict(hits=hits,captures=captures,output=[t for t,j in captures if j==0],
                named_splits=splits,timeline=timeline,final_slots=''.join(map(str,states)),overflow=exits,frames=named_frames)


def native_controls():
    intact = 0
    for w in (9,11,13,15):
        for left,right in product(range(16),repeat=2):
            x=R.named((0,left,w,right,0))
            assert dict(R.interact(x,EP)).get(x[2][0])==w
            intact+=1
    reversible = 0
    for ahead,*bits in product((0,1), repeat=5):
        old=tuple(bits); new=trap(ahead,old)
        assert trap(ahead,new)==old
        assert sum(old[:2])==sum(new[:2]) and sum(old[2:])==sum(new[2:])
        reversible+=1
    return dict(native_hit_neighbourhoods=intact,port_gate_inputs=reversible)


def main():
    counts=native_controls()
    rows=json.loads((ROOT/'reference.json').read_text())
    data=[]
    for case in rows:
        result=run(case)
        assert result['hits']==case['hits']
        expected=[] if case['omitted'] else [case['hits'][-1][0]]
        assert result['output']==expected
        assert [t for t,n in result['named_splits']]==[i+1 for i in expected]
        assert not result['overflow']
        data.append({**case,**result})
    wanted=[x for x in rows if x['gap']==2 and ((x['mask']=='111111' and not x['omitted'])
            or (x['mask']=='011111' and x['omitted'] in ([],[0])))]
    controls=[]
    for row in wanted:
        for label,opts in [('baseline',{}),('wall removed',{'backstop':0}),
                ('input disconnected',{'connected':False}),
                ('readout disconnected',{'output_connected':False}),
                ('five cells',{'depth':5}),('seven cells',{'depth':7}),
                ('rotation and renaming',{'rotation':41,'rename':183})]:
            res=run(row,observe_names=(label=='baseline'),**opts)
            hits=row['hits']
            assert res['hits']==hits
            depth=opts.get('depth',6)
            expected=[hits[depth-1][0]] if len(hits)>=depth else []
            if label in ('wall removed','input disconnected'):
                expected=[]
            assert res['output']==expected
            expect_split=[] if label=='readout disconnected' else [t+1 for t in expected]
            assert [t for t,n in res['named_splits']]==expect_split
            controls.append(dict(control=label,mask=row['mask'],omitted=row['omitted'],**res))
    summary=dict(**counts,full=sum(not r['omitted'] for r in rows),
           omissions=sum(bool(r['omitted']) for r in rows),histories=len(rows),
           hits=sum(len(r['hits']) for r in data),pulses=sum(len(r['output']) for r in data),
           min_gap=min(b[0]-a[0] for r in rows for a,b in zip(r['hits'],r['hits'][1:])),
           control_runs=len(controls),named_splits=sum(len(r['named_splits']) for r in data))
    for name,obj in [('cases.json',data),('controls.json',controls),('summary.json',summary)]:
        (ROOT/name).write_text(json.dumps(obj,ensure_ascii=False,separators=(',',':'))+'\n')
    print(json.dumps(summary))
if __name__=='__main__':
    main()
