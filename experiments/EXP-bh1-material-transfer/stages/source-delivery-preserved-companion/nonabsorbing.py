"""Uniform reversible routing before and after I. Original b2 remains on the ring."""
import json
from itertools import product
from pathlib import Path
import experiment as ex
from experiment import a,r,F

turn=a.ref.source_functions('register',{'unwrite','cross_swap'},{'MAT':1,'BACK':4})['unwrite']

def gate(ring,mark,active=True):
    node=ex.neighbour(ring,ex.site(ring,mark),1)
    current=dict(ring)[node]
    flip=bool(active and current&8)
    updated=a.ref.set_word(ring,node,current^1) if flip else ring
    return updated,node,flip

def donor_gate_test():
    for ws in product(range(16),repeat=3):
        x=r.named(ws)
        # W unwrite W equals the on-site XOR; T at both ends selects b2 as its control.
        y=a.ref.encode(turn(a.ref.encode(x,'TW')),'WT')
        for i,w in enumerate(ws):
            mark=(i,F(5,16));target=('atom',(i+1)%3)
            z,actual,_=gate(x,mark)
            assert actual==target and dict(z)[target]==dict(y)[target]
            assert r.equal(gate(z,mark)[0],x)
    return 4096*3

def run(n,mode,labels=None,rotate=0,release=gate):
    labels=tuple(range(n)) if labels is None else tuple(labels)
    C=labels[-1]
    c=(C,F(1,2));g=(C,F(5,16));m=(C,F(7,8));u=(labels[3],F(1,8))
    receiver=(labels[n//2+1],F(7,8))
    watch=(labels[0 if n==5 else n//2-1],F(1,2))
    w=[1,2,0,int(mode!='no_aux')]+[0]*(n-5)+[12]
    ring=tuple((('atom',j),val) for j,val in zip(labels,w))
    ring=ring[rotate:]+ring[:rotate];old,new=a.ref.Readout(),a.ref.Readout()
    tags=None;captures=[];gate_events=[];reads=[];late_sink=0;complete=None
    for t in range(1,n):
        x=ring
        pre,vertex1,f1=release(x,g,mode!='release_off')
        middle=r.interact(pre,a.EPS)
        half,vertex2,f2=release(middle,g,mode!='release_off')
        if f1 or f2:gate_events.append([t,f1,f2,vertex1==vertex2])
        if t<=2:assert not f1 and not f2 and r.equal(r.interact(x,a.EPS),half)
        if t==2 and mode=='reader_off':
            M=ex.site(half,m);half=a.ref.set_word(half,M,dict(half)[M]&~2)
        d=a.ref.encode(half,'D')
        if tags and t<=n-2:
            # No tag ambiguity: in this range all three occupied input slots retain
            # their sites, types and occupations through G, I, G and D.
            for v,bit in zip(tags,(4,8,8)):
                for stage in (x,pre,middle,half,d):
                    assert dict(stage)[v]&bit
            assert r.equal(d,half)
            assert ex.origin(half,4)==tags[0]
        before=ex.site(d,u);ring_i=ex.read_word(d,before,old,mode!='old_inlet_off')
        if t==2 and mode=='signal_off':
            assert dict(ring_i)[before]==8 and old.inlet
            ring_i,receipt=a.contact(ring_i,(u,),(8,),(True,),False);assert receipt==[1]
        ring=r.transport(ring_i,2)
        if t==1:assert r.equal(ring,r.forward(x,a.EPS))
        if t==2:
            K=ex.site(ring,c)
            assert dict(ring)[K]==12
            if mode=='source_off':
                ring,receipt=a.contact(ring,(c,),(4,),(True,),False);assert receipt==[1]
            if mode in ('on','new_inlet_off','at_hit_source_off','at_hit_signal_off'):
                emitted=a.ref.seam(before,ex.neighbour(ring_i,before,1))
                assert old.inlet and emitted!=K and dict(ring)[emitted]&8
                tags=(K,K,emitted)
        elif tags and t<=n-2:
            s,b0,b1=tags
            tags=(a.ref.seam(ex.neighbour(ring_i,s,-1),s),
                  a.ref.seam(b0,ex.neighbour(ring_i,b0,1)),
                  a.ref.seam(b1,ex.neighbour(ring_i,b1,1)))
            assert dict(ring)[tags[0]]&4 and dict(ring)[tags[1]]&8 and dict(ring)[tags[2]]&8
        P=ex.site(ring,receiver);S=ex.neighbour(ring,P,1)
        ontime=t==n-2
        if tags and ontime:
            source,companion,permission=tags
            assert source==S and permission==P and companion!=P
            assert companion==ex.site(ring,watch)
            assert dict(ring)[S]==4 and dict(ring)[P]==8
            if mode=='at_hit_source_off':
                ring=a.ref.set_word(ring,S,dict(ring)[S]&~4);late_sink=1
            if mode=='at_hit_signal_off':
                ring=a.ref.set_word(ring,P,dict(ring)[P]&~8);late_sink=1
        original=ring
        use_W=mode!='W_off'
        stage=a.ref.encode(ring,'W') if use_W else ring
        before_word=dict(stage)[P]
        read=ex.read_word(stage,P,new,mode!='new_inlet_off')
        ring=a.ref.encode(read,'W') if use_W else read
        if new.inlet:captures.append(t)
        if use_W:
            expected=a.ref.set_word(original,S,dict(original)[S]&~4) if new.inlet else original
            assert r.equal(ring,expected)
        if tags and ontime:
            source,companion,permission=tags
            complete={'companion_before':bool(dict(original)[companion]&8),
                      'companion_after':bool(dict(ring)[companion]&8),
                      'permission_after':bool(dict(ring)[permission]&8),
                      'source_after':bool(dict(ring)[source]&4),'O1':new.cells[1].incoming,
                      'separate_owners':len({source,companion,permission})==3}
            assert complete['companion_before'] and complete['companion_after'] and complete['separate_owners']
        reads.append(dict(t=t,old_O0=old.inlet,receiver_input=before_word,new_O0=new.inlet,new_O1=new.cells[1].incoming))
    assert captures==([n-2] if mode in ('on','old_inlet_off') else [])
    if mode=='on':
        assert gate_events[0]==[3,True,True,True]
        assert complete['permission_after'] and not complete['source_after']
    if mode=='new_inlet_off':
        assert complete['permission_after'] and complete['source_after']
    if captures:
        for _ in range(4):new.step(0)
        assert new.cells[5].stored
    return dict(captures=captures,gate_events=gate_events,at_arrival=complete,late_sink=late_sink,trace=reads)

def main():
    modes=['on','source_off','signal_off','reader_off','no_aux','old_inlet_off','W_off',
           'release_off','new_inlet_off','at_hit_source_off','at_hit_signal_off']
    results={n:{m:run(n,m) for m in modes} for n in range(5,17)}
    count=0
    for n in (5,8,12):
        for i in range(n):
            for m in modes:
                assert run(n,m,[71-5*j for j in range(n)],i)==results[n][m];count+=1
    print(json.dumps({'local_gate_checks':donor_gate_test(),'renaming_rotation_modes':count,'runs':results},indent=2))
if __name__=='__main__':main()
