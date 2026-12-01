"""Path and particle identity on BH1 between I2 and Q2. Run: python check.py."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb, pi, sqrt
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/"upstream"))
import r130_reference as r
import apparatus
import replay as cylinder
import response_checks


def invert_names(x):
    return tuple(map(invert_names,x)) if isinstance(x,list) else x


def site(ring,bit):
    (u,)=[n for n,s in ring if s&bit]
    return u


def edge(u,v):
    return r.join(r.right(u),r.left(v))


def around(labels,rot):
    ring=tuple((("atom",k),s) for k,s in zip(labels,(1,2,12)))
    ring=ring[rot:]+ring[:rot]
    y=site(r.forward(ring,(1,-1)),4)
    mid=r.interact(r.forward(ring,(1,-1)),(1,-1))
    src=r.right(y)
    assert site(mid,4)==src and site(mid,8)==r.left(y)
    k=edge(r.left(y),src)
    return mid,src,k


def move(ring,i,j):
    rows=list(ring)
    u,a=rows[i]
    v,b=rows[j]
    if i!=j:
        rows[i]=(u,(a&~4)|(b&4))
        rows[j]=(v,(b&~4)|(a&4))
    return tuple(rows)


def blind_transport(mid,src,offset):
    i=[u for u,_ in mid].index(src)
    stage=move(mid,i,(i+offset)%len(mid))
    return stage,r.transport(stage,2)


def intercepted(mid,src,offset,cut):
    """Intercept a2 only as it attempts a selected directed transfer, after any input coupling."""
    names=[u for u,_ in mid]
    i=names.index(src)
    j=(i+offset)%len(mid)
    stage=dict(move(mid,i,j))
    hit=None
    if offset and dict(mid)[src]&4 and stage[names[j]]&4 and offset in cut:
        hit=["neighbour",src,names[j]]
        stage[names[j]] &= ~4
    if stage[src]&4 and 0 in cut:
        hit=["Q",src,edge(names[i-1],src)]
        stage[src] &= ~4
    return r.transport(tuple(stage.items()),2),hit


def support(mid,src,k):
    # Compare two executions of the archived Q for each possible loaded bit.
    # Deletion here is a mathematical intervention on a fixed post-I graph.
    names=[u for u,_ in mid]
    original=names.index(src)
    controls=[]
    for offset in (0,-1,1):
        stage,out=blind_transport(mid,src,offset)
        j=(original+offset)%len(mid)
        assert site(stage,4)==names[j] and site(out,8)==k
        dest=edge(names[j-1],names[j])
        assert site(out,4)==dest
        for mask in range(8):
            base=tuple((u,(s&~4)|(4 if mask>>h&1 else 0)) for h,(u,s) in enumerate(mid))
            for index in range(3):
                changed=tuple((u,s^4 if h==index else s) for h,(u,s) in enumerate(base))
                _,first=blind_transport(base,src,offset)
                _,second=blind_transport(changed,src,offset)
                # The swap permutes the source slots, Q reads the a-bit of its successor.
                moved=index
                if index==original:
                    moved=j
                elif index==j:
                    moved=original
                changes={u:a^b for (u,a),(v,b) in zip(first,second) if a!=b}
                assert [u for u,_ in first]==[u for u,_ in second]
                assert changes=={edge(names[moved-1],names[moved]):4}
        controls.append(dict(offset=offset,edge_exchange=None if not offset else [src,names[j]],
                             Q_input=names[j],Q_seam=dest,word=dict(out)[dest],b2_seam=k))
    assert len({str(x["Q_seam"]) for x in controls})==3
    # A diagnostic catch on every allowed exit into the ring. Record the unique token
    # where the exchange or ordinary Q would first transmit it, then clear only its bit.
    masks=[]
    for flags in product((False,True),repeat=3):
        cut=[i for i,enabled in zip((-1,0,1),flags) if enabled]
        for row in controls:
            offset=row["offset"]
            out,hit=intercepted(mid,src,offset,cut)
            count=sum(bool(s&4) for _,s in out)
            assert count+int(hit is not None)==1 and site(out,8)==k
            assert (offset in cut)==(hit is not None)
            if count:
                assert site(out,4)==row["Q_seam"]
            masks.append(dict(offset=offset,cut=cut,interception=hit,a2_at_ring_outputs=count))
    return controls,masks


def layers(mid):
    result={}
    for n in (3,4,7):
        f=cylinder.restrict_map(cylinder.four_words(n))
        words={a for a in f if cylinder.active(a)}
        basis={(cylinder.layer(a)[0],cylinder.coordinates(a)[0]):a for a in words}
        us=sorted({u for u,t in basis})
        assert len(basis)==len(words)==n*len(us)
        shifts=0
        for (u,t),a in basis.items():
            for delta in (-1,1):
                entry=u+delta,t
                if entry not in basis:
                    continue
                # Use a1 as the fixed origin. u and v rise together, t stays fixed.
                shifted=tuple((a[i]&3)|(a[(i-delta)%n]&12) for i in range(n))
                assert cylinder.canonical(shifted)==basis[entry]
                shifts+=1
        result[str(n)]=dict(active=len(words),u=us,directed_shift_terms=shifts)
    assert cylinder.layer(r.word(mid))==(2,1)
    ref=response_checks.cylinder()
    assert ref["(0, 1/5)"]["layer_probabilities"]==["1/3","0","1/3","0","1/3"]
    result["published_L7_center"]=ref["(1/49, 1/5)"]["center_weight"]
    return result


def tagged_medium(n,d):
    # Integer multiplicities for a single labelled classical walker. For each unused
    # branch there are four equally likely continuations: left, stay, stay, right.
    # Seen/not seen is an analysis flag, not an absorbing boundary in the medium.
    current={(0,False):1}
    first_hits=[]
    for tick in range(1,n+1):
        later=defaultdict(int)
        first=0
        for (x,seen),count in current.items():
            for dx,multiplicity in ((-1,1),(0,2),(1,1)):
                dest=x+dx
                mass=multiplicity*count
                later[dest, seen or dest==d]+=mass
                if not seen and dest==d:
                    first+=mass
        first_hits.append(first)
        current=later
        assert sum(current.values())==4**tick
    at=sum(count for (pos,_),count in current.items() if pos==d)
    seen=sum(count for (_,seen),count in current.items() if seen)
    assert first_hits[:d-1]==[0]*(d-1) and first_hits[d-1]==1
    assert at==comb(2*n,n+d)
    # Reflection of 1D symmetric nearest-neighbour paths, including holding times.
    assert seen==at+2*sum(comb(2*n,n+j) for j in range(d+1,n+1))
    return dict(at=Fraction(at,4**n),ever=Fraction(seen,4**n),earliest=d,
                first_at_earliest=Fraction(1,4**d))


def swap_input(word,tag_in_port):
    return (word & ~4) | (tag_in_port<<2), int(bool(word&4))


def labelled_record(src,d,n):
    # Fixed before reading any path. Use a platform-independent bit stream.
    # Each pair of bits selects left, stay, stay or right. Log every step,
    # including waits, until the first hit or timeout in this finite window.
    samples=[]
    for seed in range(32):
        pos=0
        events=[]
        for tick in range(n):
            if tick%128==0:
                block=sha256(f"BH1-tag/{seed}/{tick//128}".encode()).digest()
            pick=(block[(tick%128)//4]>>(2*(tick%4)))&3
            shift=(-1,0,0,1)[pick]
            events.append([tick+1,pos,pos+shift])
            pos+=shift
            if pos==d:
                break
        samples.append(dict(seed=seed,hit=len(events) if pos==d else None,events=events))
    first=next(row for row in samples if row["hit"] is not None)
    return dict(carrier="initial a2 at C",added_input_edge=[src,["meter",0,0,0]],
                receiver=["meter",0,d,0],all_seeds_first_hits=[row["hit"] for row in samples],
                first_success_in_seed_order=first)


def apparatus_test(mid,src,k):
    model=apparatus.Exchange(1)
    tips=apparatus.assembly((0,0))
    o,dest=tips["O"],tips["Y"]
    delta=tuple(b-a for a,b in zip(o,dest))
    enabled=(False,True,False)
    disabled=(False,False,False)
    d=delta[1]
    assert delta==(0,12,0)
    n=model.window
    tag=tagged_medium(n,d)
    signal=model.trace(delta,enabled)
    # Compare the complete independently generated one-axis kernel with the archive.
    expected=np.array([0. if t<d else comb(2*t,t+d)/4**t for t in range(n+1)])
    residual=float(np.max(abs(signal-expected)))
    assert residual<1e-13 and np.all(model.trace(delta,disabled)==0)
    peak=model.send(o,dest,enabled)
    assert peak==289 and model.send(o,dest,disabled) is None
    assert n/model.rate < pi*sqrt(11/8)/2
    for word,loaded in product(range(16),range(2)):
        out,port=swap_input(word,loaded)
        assert swap_input(out,port)==(word,loaded)
        assert int(bool(word&4))+loaded==int(bool(out&4))+port
    scenarios=[]
    for coupled,axis,ring_block in product((False,True),repeat=3):
        # Baseline #103 independently launches a field after the event. The outlet
        # itself has no a2 coupling. The new control uses a SWAP with an empty O
        # *instead* of generating an independent pulse. No tag is cloned.
        native=dict(mid)
        tag_in_O=0
        if coupled:
            native[src],tag_in_O=swap_input(native[src],tag_in_O)
        after,hit=intercepted(tuple(native.items()),src,0,(-1,0,1) if ring_block else ())
        caught=int(hit is not None)
        ring_count=sum(bool(s&4) for _,s in after)
        assert tag_in_O+caught+ring_count==1 and site(after,8)==k
        if ring_count:
            assert site(after,4)==k
        ever=tag["ever"] if axis and tag_in_O else Fraction(0)
        at=tag["at"] if axis and tag_in_O else Fraction(0)
        scenarios.append(dict(added_input_swap=coupled,transverse_axis=axis,
            ring_exit_intercepted=ring_block,caught=caught,a2_in_ring=ring_count,
            a2_in_meter=tag_in_O,b2_at_K=1,first_visit_by_512=float(ever),in_tip_at_512=float(at),
            ensemble_field_peak_read_at=model.send(o,dest,enabled if axis else disabled)))
    return dict(source=src,receiver="external tip Y",receiver_xyz=dest,steps=n,
                named_time_before_Q=n/model.rate,native_clock_model_Q=pi*sqrt(11/8)/2,
                peak_read=peak,first_possible=tag["earliest"],
                first_at_earliest=str(tag["first_at_earliest"]),archive_curve_max_error=residual,
                cases=scenarios,sample_trajectories=labelled_record(src,d,n))


def main():
    previous=json.loads((ROOT/"upstream"/"previous_result.json").read_text())["witness"]
    mid,s,k=around((0,1,2),0)
    assert r.equal(mid,invert_names(previous["trials"]["address"][1]["before"]))
    routes,blocked=support(mid,s,k)
    for recorded in previous["nearest_neighbour_controls"]:
        i=next(x for x in routes if x["offset"]==recorded["swap_offset"])
        assert i["Q_seam"]==invert_names(recorded["receiver"]) and i["word"]==recorded["word"]
    for labels in permutations(range(3)):
        for rotation in range(3):
            support(*around(labels,rotation))
    return dict(trace=routes,cut_diagnostic=blocked,bit_flip_tests_per_origin=3*8*3,
                renamings_and_rotations=18,layers=layers(mid),meter=apparatus_test(mid,s,k),
                source_hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/"upstream").glob("*")) if p.is_file()})


if __name__=="__main__":
    print(json.dumps(main(),indent=2,allow_nan=False))

