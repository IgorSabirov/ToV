"""BH1 source release and capture. Python 3.11+, no dependencies."""
import json
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from collections import Counter

sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
import apparatus as a
r=a.r

def site(ring,mark):
    return a.at(ring,mark)

def neighbour(ring,node,shift):
    order=[v for v,_ in ring]
    return order[(order.index(node)+shift)%len(order)]

def origin(ring,bit):
    match=[v for v,w in ring if w&bit]
    assert len(match)==1
    return match[0]

def normalized(ring,bit):
    idx=next(i for i,(_,w) in enumerate(ring) if w&bit)
    return r.word(ring[idx:]+ring[:idx])

def read_word(ring,node,box,enabled):
    before=dict(ring)[node]
    after,_,overflow=box.step(before if enabled else 0)
    assert not overflow
    return a.ref.set_word(ring,node,after) if enabled else ring

def shutter(ring,mark,enabled):
    # All operations including the reverse pass use the original named functions.
    encoded=a.ref.encode(ring,'TQQ')
    out,counts=a.contact(encoded,(mark,),(4,),(enabled,),False)
    restored=a.ref.encode(out,'TQQ',inverse=True)
    neighbor=neighbour(ring,site(ring,mark),1)
    current=dict(ring)[neighbor]
    assert counts==[int(enabled and bool(current&8))]
    predicted=a.ref.set_word(ring,neighbor,current&~8) if enabled else ring
    assert r.equal(restored,predicted)
    return restored,counts[0],neighbor

def run(n,mode='on',labels=None,rotate=0):
    labels=tuple(range(n)) if labels is None else tuple(labels)
    C=labels[-1]
    central=(C,F(1,2)); trigger=(C,F(5,16)); reader=(C,F(7,8))
    inlet=(labels[3],F(1,8)); output=(labels[n//2+1],F(7,8))
    words=[1,2,0,1]+[0]*(n-5)+[12]
    if mode=='no_aux':words[3]=0
    ring=tuple((('atom',i),w) for i,w in zip(labels,words,strict=True))
    ring=ring[rotate:]+ring[:rotate]
    old,new=a.ref.Readout(),a.ref.Readout()
    drain_hits=[];captures=[];raw_sink=[];trace=[]
    # Main observation window contains Q(n-1), one full cycle after the registered arrival.
    for t in range(1,n):
        previous=ring
        half=r.interact(ring,a.EPS)
        if t==2 and mode=='reader_off':
            h=site(half,reader)
            half=a.ref.set_word(half,h,dict(half)[h]&~2)
        collided=a.ref.encode(half,'D')
        if mode in ('on','new_inlet_off') and 3<=t<=n-2:
            assert r.equal(collided,half)
        U=site(collided,inlet)
        before_old=dict(collided)[U]
        preQ=read_word(collided,U,old,mode!='old_inlet_off')
        if t==2 and mode=='signal_off':
            assert before_old==9 and old.inlet==1 and dict(preQ)[U]==8
            preQ,got=a.contact(preQ,(inlet,),(8,),(True,),False)
            assert got==[1]
        q=r.transport(preQ,2)
        k=site(q,central)
        if t==1:
            assert r.equal(q,r.forward(previous,a.EPS)) and dict(q)[k]==12
        if t==2:
            assert dict(q)[k]==12
            if mode in ('on','new_inlet_off'):
                assert old.inlet==1 and old.cells[1].incoming==1
                emitted=a.ref.seam(U,neighbour(preQ,U,1))
                assert emitted!=k and dict(q)[emitted]&8
                assert sum(bool(w&8) for _,w in q)==2 and origin(q,4)==k
            if mode=='source_off':
                q,got=a.contact(q,(central,),(4,),(True,),False)
                assert got==[1]
        ring,removed,target=shutter(q,trigger,mode!='release_off')
        if removed:drain_hits.append(t)
        if t in (1,2) and mode in ('on','new_inlet_off'):
            assert (site(q,trigger)==k) == (t==1)
            assert (target==k) == (t==2)
        if mode in ('on','new_inlet_off') and 2<=t<=n-2:
            assert normalized(ring,8)==(8,)+(0,)*(n-2-t)+(4,1,2)
            assert sum(bool(w&4) for _,w in ring)==sum(bool(w&8) for _,w in ring)==1
        P=site(ring,output)
        successor=neighbour(ring,P,1)
        before=dict(ring)[P]
        sender=dict(ring)[successor]
        before_detector=ring
        use_w=mode!='W_off'
        enc=a.ref.encode(ring,'W') if use_w else ring
        ready=dict(enc)[P]
        read=read_word(enc,P,new,mode!='new_inlet_off')
        ring=a.ref.encode(read,'W',inverse=True) if use_w else read
        if new.inlet:
            captures.append(t)
            assert new.cells[1].incoming==1
        # An isolated named identity check: everything is restored except the exact incoming bit.
        if use_w:
            after=a.ref.set_word(before_detector,successor,sender&~4) if new.inlet else before_detector
            assert r.equal(ring,after)
        if t==1:
            assert r.equal(ring,q) and not removed and not new.inlet
        if mode in ('on','new_inlet_off') and t==n-2:
            assert before==8 and sender==4 and ready==9
            assert origin(before_detector,4)==successor and origin(before_detector,8)==P
            assert site(before_detector,inlet)!=P
            assert dict(ring)[P]&8 and bool(dict(ring)[successor]&4)==(mode=='new_inlet_off')
        # Parallel downstream observation: nondestructive count after Q at the original station.
        if dict(q)[site(q,inlet)]&4:
            raw_sink.append((t,dict(q)[site(q,inlet)]))
        trace.append({'t':t,'after_I_size':len(half),'old_device':old.inlet,
                      'removed_b2':removed,'P_before':before,'P_successor_before':sender,
                      'P_after_W':ready,'O0':new.inlet,'O1':new.cells[1].incoming})
    event_mode=mode in ('on','old_inlet_off')
    assert captures==([n-2] if event_mode else [])
    if mode in ('on','old_inlet_off','new_inlet_off','W_off','signal_off','no_aux','source_off','reader_off'):
        assert 2 in drain_hits
    if mode in ('on','new_inlet_off'):
        assert drain_hits==[2]
    if mode=='new_inlet_off':
        assert raw_sink==[(n-1,6)]
    if mode=='on':
        assert not raw_sink
    # Five isolated internal advances after the receipt. The main trace already includes the first.
    if event_mode:
        assert new.cells[2].incoming==1
        for _ in range(4):new.step(0)
        assert new.cells[5].stored==1
    return {'captures':captures,'drain':drain_hits,'old_site_a2_after_Q':raw_sink,
            'source_in_cell5_after_isolated_tail':bool(event_mode),'trace':trace}

def protection():
    ncases=0
    for surrounding in product(range(16),repeat=3):
        for slot in range(4):
            words=surrounding[:slot]+(12,)+surrounding[slot:]
            ring=r.named(words); C=ring[slot][0]
            h=r.interact(ring,a.EPS)
            L,S=r.left(C),r.right(C)
            assert neighbour(h,L,1)==S and (dict(h)[L],dict(h)[S])==(8,4)
            d=a.ref.encode(h,'D')
            assert (dict(d)[L],dict(d)[S])==(8,4)
            q=r.transport(d,2)
            assert dict(q)[a.ref.seam(L,S)]==12
            ncases+=1
    return ncases

def main():
    modes=['on','source_off','signal_off','reader_off','no_aux','old_inlet_off','W_off',
           'release_off','new_inlet_off']
    out={}
    for n in range(5,17):
        out[n]={mode:run(n,mode) for mode in modes}
    rename=0
    for n in (5,8,12):
        for i in range(n):
            for mode in modes:
                assert run(n,mode,[25-3*j for j in range(n)],i)==out[n][mode]
                rename+=1
    print(json.dumps({'one_step_protection_cases':protection(),'renamed_rotations_modes':rename,
                      'modes':modes,'measurements':out},indent=2))
if __name__=='__main__':
    main()
