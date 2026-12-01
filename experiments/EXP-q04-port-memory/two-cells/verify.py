"""Confirm exact source trajectories, causal interventions, closed-ring lifetime and open-line tail."""
import json
from pathlib import Path
from contact import collision
from model import prepare, local_step, trace, written
from witness import witnesses

ROOT=Path(__file__).resolve().parent
A,B=32,29
SEED='000228838222'
GUARD={19:2,21:2,23:2,24:2}


def divider(w, low, high):
    for p in range(high,low-1,-1):
        if p not in w and all(x<=p or not (v&5) for x,v in w.items()):
            return p
    return None


def desired(mask):
    return [{},{1:A},{2:A},{1:A,2:B}][mask]


def window(w,tags):
    return dict(words={p:w.get(p,0) for p in range(27,36)},tags=dict(tags))


def open_trial(g,mask):
    expected=desired(mask)
    captures=[];errors=[];arrived={}
    for t,w,tags,out in trace(SEED,g,mask,g+55):
        for j,cell in expected.items():
            if tags[j]==(cell,2) and written(w,cell):
                arrived.setdefault(j,t)
            elif j in arrived:
                errors.append([t,'lost',j])
            if tags[j]==(cell,1) and (w.get(cell),out.get(cell))==(9,6):
                captures.append([t,j,cell])
        for cell in (A,B):
            if w.get(cell,0)&2 and not any(tags[j]==(cell,2) and dst==cell for j,dst in expected.items()):
                errors.append([t,'background mark',cell])
        p=divider(w,-5,B-1)
        if p is not None:
            good=len(arrived)==len(expected) and not errors and len(captures)==len(expected)
            return dict(ok=good, writes=captures, first_read=arrived,cut=[t,p],errors=errors[:5])
    raise AssertionError('No separating cut in this trial')


def four_lifetimes(guard):
    rows=[]
    for mode in range(4):
        w,tags=prepare(SEED,3,mode)
        w.update(guard)
        for t in range(1501):
            z,nt,d=local_step(w,tags,96)
            dense=tuple(w.get(x,0) for x in range(96))
            out=collision(dense)
            assert collision(out,inverse=True)==dense
            assert all(z.get(x,0)==((out[x]&10)|(out[(x+1)%96]&5)) for x in range(96))
            assigned=desired(mode)
            active={j:x for j,x in assigned.items() if t>=(1 if j==1 else 4 if mode==2 else 7)}
            bad=any(not written(w,x) or tags[j]!=(x,2) for j,x in active.items())
            bad|=any(bool(w.get(x,0)&2)!=(x in active.values()) for x in (A,B))
            if bad:
                rows.append(dict(mode=mode,first_wrong=t,frame=window(w,tags),previous=previous))
                break
            previous=dict(t=t,ports=window(w,tags),after_D={i:d.get(i,0) for i in (A,B)})
            w,tags=z,nt
    assert len(rows)==4
    return rows


def cuts():
    result=[]
    for component,src,lane in [('ordinary',None,0),('data wire',32,1),('protection wire',33,4)]:
        w,tags=prepare(SEED,3,3)
        frames=[]
        for t in range(16):
            z,nt,out=local_step(w,tags)
            frames.append(dict(t=t,**window(w,tags),D={x:out.get(x,0) for x in range(27,36)}))
            if t==3 and src is not None:
                assert out[src]&lane
                z[src-1]&=~lane
                if z[src-1]==0:del z[src-1]
                if lane==1:
                    assert nt.pop(2)==(31,1)
            w,tags=z,nt
        result.append(dict(control=component,frames=frames))
    assert result[0]['frames'][7]['tags']=={1:(32,2),2:(29,2)}
    assert result[1]['frames'][7]['tags']=={1:(32,2)}
    assert result[1]['frames'][7]['words'][B]&2==0
    assert result[2]['frames'][5]['tags'][1]==(31,1)
    return result


def induction():
    # One QD step at x depends only on old x-1,...,x+2.
    # Choose the common boundary x>=12, well left of the causal cones below.
    facts=[]
    for mode in (0,1):
        base=next(r for r in trace(SEED,3,mode,37) if r[0]==37)
        w=base[1]
        assert divider(w,-5,12)==12
        right={x:v for x,v in w.items() if x>=12}
        rows=list(trace(SEED,41,mode+2,48))
        initial=rows[37]
        assert {x:v for x,v in initial[1].items() if x>=12}=={**right,36:1}
        d=open_trial(41,mode+2)
        finish,cut=d['cut']
        assert cut-(finish-37)>=12 and cut<B and d['ok']
        facts.append(dict(first_present=mode,stable_region_start=12,empty_site=12,
                          base_time=37,base_right=right,second_at=36,final_cut=[finish,cut],
                          elapsed_from_entry=finish-37,leftmost_dependency=cut-(finish-37)))
    return facts


def main():
    gtable={g:[open_trial(g,m) for m in range(4)] for g in range(1,42)}
    assert all(all(v['ok'] for v in gtable[g]) for g in range(3,42))
    assert all(not gtable[g][3]['ok'] for g in (1,2))
    for g in range(3,42):
        assert gtable[g][3]['first_read']=={1:1,2:g+4}
        assert gtable[g][2]['first_read']=={2:g+1}
    ring=four_lifetimes({})
    guarded=four_lifetimes(GUARD)
    assert [v['first_wrong'] for v in ring]==[278,98,188,97]
    assert [v['first_wrong'] for v in guarded]==[354,177,182,183]
    y=dict(seed=SEED,marked_ports=[A,B],open_trials=gtable,tail_proof=induction(),
           interventions=cuts(),ring96=ring,guard=GUARD,guarded_ring96=guarded,
           radiation_baseline=witnesses(SEED,{}),radiation_guarded=witnesses(SEED,GUARD))
    (ROOT/'result.json').write_text(json.dumps(y,sort_keys=True,indent=2)+'\n')
    print('open four-mode tests g=3..41 PASS; fixed rings, two wire cuts and delay induction PASS')
if __name__=='__main__':main()
