"""Test published primitives on the two native BH1 half-steps; Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import hashlib
import json
import sys

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'donor'))
import check as audit
from memory import Receiver

R,Q,W=audit.R,audit.Q,audit.W
EPS=(1,-1)

class Probe(Receiver):
    """Read the newly exchanged input before the exact original advance method consumes it."""
    def advance(self):
        self.mouth_at_entry=self.cells[0].incoming
        return super().advance()

class EdgeCut(Probe):
    """Diagnostic sink on the output leg from cell 0, before cell 1 can use it."""
    def __init__(self):
        super().__init__()
        self.intercepted=0

    def advance(self):
        result=super().advance()
        self.intercepted+=self.cells[1].incoming
        self.cells[1].incoming=0
        return result

def state_of(box):
    return [(x.incoming,x.stored,x.ready) for x in box.cells]

def step_read(box,word):
    word_out,signals,overflow=box.step(word)
    assert not overflow
    slots=[(i,'incoming') for i,x in enumerate(box.cells) if x.incoming]
    slots.extend((i,'stored') for i,x in enumerate(box.cells) if x.stored)
    return word_out, {'mouth_before_advance':box.mouth_at_entry,'data_after_advance':slots,
                      'witness_indices':[i for i,v in enumerate(signals) if v]}

def put(ring,u,value):
    return tuple((n,value if n==u else w) for n,w in ring)

def raw_box(ring,site,box,encoded,connected):
    routed=W.cross_swap(ring) if encoded else ring
    word=dict(routed)[site]
    resulting,log=step_read(box,word if connected else 0)
    if connected:routed=put(routed,site,resulting)
    after=W.cross_swap(routed) if encoded else routed
    return after,log

def seam(u,v):
    return R.join(R.right(u),R.left(v))

def encounter(half,mark,encoded=True,remove=False,connected=True):
    box=Probe()
    site,=Q.hosts(half,(mark,))
    source=audit.owner(half,4)
    if remove:half=put(half,source,dict(half)[source]&~4)
    clean,log=raw_box(half,site,box,encoded,connected)
    after=R.transport(clean,2)
    base=R.transport(half,2)
    k=audit.owner(base,8)
    unchanged=R.equal(base,after)
    assert audit.owner(after,8)==k
    if encoded:
        assert (not bool(log['mouth_before_advance']))==unchanged
        assert audit.count(after,4)+len(log['data_after_advance'])==int(not remove)
    return dict(captured=log['mouth_before_advance'],word_at_K=dict(after)[k],unchanged=unchanged,
                outside=log['data_after_advance']),box

def receiver_tests():
    frames=audit.first_frames((0,1,2),0)
    result={}
    # Actual donor wiring (sole b2 host); on both native full and half frames its a1 slot is empty.
    bare=Probe()
    for ring in frames:
        new,log=raw_box(ring,audit.owner(ring,8),bare,False,True)
        assert R.equal(new,ring) and not log['data_after_advance'] and not log['mouth_before_advance']
    # Original model positive control. Compare a marked observer to a normal instance at every step.
    observed,normal=Probe(),Receiver()
    path=[]
    for w in [9]+[0]*6:
        value,log=step_read(observed,w)
        plain,signals,overflow=normal.step(w)
        assert value==plain and state_of(observed)==state_of(normal) and not overflow
        assert [i for i,s in enumerate(signals) if s]==log['witness_indices']
        path.append(log)
    result['positive_original_receiver']=path
    hist=Counter()
    for atom,k in product(range(3),range(64)):
        mark=atom,Fraction(k,64)
        trials=[encounter(frames[i],mark) for i in (1,3)]
        bits=tuple(x[0]['captured'] for x in trials)
        expected=(atom==2 and k<32, atom==2 and 16<=k<32)
        assert bits==expected
        hist[''.join(map(str,bits))]+=1
        if not bits[0]:
            # True sequential run, carry literal post-Q ring AND receiver through the second interaction.
            box=Probe()
            current=frames[0]
            for _ in (1,2):
                half=R.interact(current,EPS)
                site,=Q.hosts(half,(mark,))
                changed,log=raw_box(half,site,box,True,True)
                assert not log['mouth_before_advance']
                current=R.transport(changed,2)
            assert R.equal(current,frames[4])
    result['two_independent_native_frames']={x:hist[x] for x in ('00','10','11','01')}
    result['sequential_first_intact']=hist['00']+hist['01']
    witnesses={}
    for x in (Fraction(1,3),Fraction(7,8)):
        mark=(2,x)
        witnesses[str(x)]={}
        for i in (1,3):
            run,box=encounter(frames[i],mark)
            empty,unused=encounter(frames[i],mark,remove=True)
            off,unused=encounter(frames[i],mark,connected=False)
            assert empty['captured']==off['captured']==0
            longpath=[run['outside']]
            for _ in range(5):longpath.append(step_read(box,0)[1]['data_after_advance'])
            witnesses[str(x)]['I'+str((i+1)//2)]=dict(on=run,source_absent=empty,detached=off,path=longpath)
    result['address_controls']=witnesses
    for labels in permutations(range(3)):
        for rot in range(3):
            f=audit.first_frames(labels,rot)
            for x in (Fraction(1,3),Fraction(7,8)):
                for i in (1,3):
                    actual=encounter(f[i],(labels[2],x))[0]
                    assert actual==witnesses[str(x)]['I'+str((i+1)//2)]['on']
    return result

def mounted_box(labels,rotation,x,control='on'):
    """Explicit alternative wiring to existing Q04 inputs, chosen by this experiment."""
    mark=(labels[2],x)
    box=EdgeCut() if control=='edge_cut' else Probe()
    state=audit.first_frames(labels,rotation)[0]
    log=[]
    for t in (1,2):
        half=R.interact(state,EPS)
        site,=Q.hosts(half,(mark,))
        sites=[u for u,_ in half]
        pred=sites[(sites.index(site)-1)%len(sites)]
        if t==2 and control=='source_removed':
            src=audit.owner(half,4)
            half=put(half,src,dict(half)[src]&~4)
        if t==2 and control=='reader_removed':
            half=put(half,site,dict(half)[site]&~2)
        w=dict(half)
        c=int(bool(w[site]&2))
        v=int(bool(w[pred]&4))
        # Original memory.step expects its enable on mask 8 and its payload on mask 1.
        # Feed it the named b1 and preceding a2 from BH1, and return the data leg to that same a2.
        connected=control!='inlet_off'
        after,out=step_read(box,(8*c+v) if connected else 0)
        changed=put(half,pred,(w[pred]&~4)|((after&1)<<2)) if connected else half
        state=R.transport(changed,2)
        ref=R.transport(half,2)
        k=audit.owner(ref,8)
        assert audit.owner(state,8)==k
        assert audit.count(state,4)+len(out['data_after_advance'])+getattr(box,'intercepted',0)==int(control!='source_removed' or t!=2)
        log.append({'reader':c,'mouth':out['mouth_before_advance'],'data':out['data_after_advance'],
                    'a2_in_seam':int(bool(dict(state)[k]&4)),'b2_in_seam':1})
        if t==1:assert R.equal(state,audit.first_frames(labels,rotation)[2])
    track=[log[-1]['data']]
    for t in range(5):
        track.append(step_read(box,0)[1]['data_after_advance'])
    return {'cuts':log,'track':track,'intercepted':getattr(box,'intercepted',0)}

def mounted_tests():
    result={c:mounted_box((0,1,2),0,Fraction(7,8),c)
            for c in ('on','inlet_off','source_removed','reader_removed','edge_cut')}
    assert [result[k]['cuts'][1]['mouth'] for k in result]==[1,0,0,0,1]
    assert [result[k]['cuts'][1]['a2_in_seam'] for k in result]==[0,1,0,1,0]
    assert result['edge_cut']['intercepted']==1 and not any(result['edge_cut']['track'])
    assert result['on']['track']==[[(i,'incoming')] for i in range(1,6)]+[[(5,'stored')]]
    for labels in permutations(range(3)):
        for rotation in range(3):
            for c,row in result.items():
                assert mounted_box(labels,rotation,Fraction(7,8),c)==row
    result['x_1_8']=mounted_box((0,1,2),0,Fraction(1,8))
    result['x_5_8']=mounted_box((0,1,2),0,Fraction(5,8))
    assert result['x_1_8']==result['on'] and result['x_5_8']['cuts'][-1]['mouth']==0
    return result


def load_add():
    # Compile the verbatim Fig. 15 table construction and I3 using their pinned source.
    import ast
    top=ast.parse(audit.source('add3')).body
    selected=[]
    for n in top:
        if isinstance(n,ast.FunctionDef) and n.name in {'collision','geometry_interaction','mirror'}:
            selected.append(n)
        elif isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in {'DR','DL'} for t in n.targets):
            selected.append(n)
        elif isinstance(n,ast.For) and isinstance(n.target,ast.Name) and n.target.id=='z':
            selected.append(n)
    env={'R':{'left':R.left,'right':R.right,'join':R.join}}
    exec(compile(ast.Module(body=selected,type_ignores=[]),'add3.py','exec'),env)
    return env['collision'],env['geometry_interaction']

D,I3=load_add()

def advance(ring,padding):
    words=D(R.word(ring))
    before=tuple((n,w) for (n,_),w in zip(ring,words,strict=True))
    g=I3(before,padding)
    assert R.equal(before,g)  # tests below have either an empty third lane or a single quantum
    return R.transport(g,3)

def verify_add():
    half=audit.first_frames((0,1,2),0)[3]
    L,S,M=[u for u,w in half]
    assert tuple(R.word(half))==(8,4,3) and Q.hosts(half,((2,Fraction(7,8)),))==(M,)
    for remove in (False,True):
        state=put(half,S,dict(half)[S] & ~4) if remove else half
        for pad in (0,1):
            rings=state
            for i in range(18):
                rings=advance(rings,pad)
                assert not any(w&48 for _,w in rings)
    path=[M,seam(S,M),S,seam(L,S),L,seam(M,L)]
    names=['M','seam(S,M)','S','K=seam(L,S)','L','seam(M,L)']
    prepared=put(put(half,S,0),M,dict(half)[M]|16)
    empty=put(put(half,S,0),M,dict(half)[M])
    for pad in (0,1):
        rings,blank=prepared,empty
        for j in range(19):
            assert audit.owner(rings,16)==path[j%6] and len(rings)==3
            assert R.equal(tuple((u,w & ~16) for u,w in rings),blank)
            assert audit.count(rings,32)==0
            rings,blank=advance(rings,pad),advance(blank,pad)
    # The general Python writer accepts bit 16; original Q03 period selects bits 4/8.
    writer=[]
    for strong in (True,False):
        before=half if strong else put(half,S,0)
        fresh,logs=Q.contact(before,((2,Fraction(7,8)),),(16,),(True,),True)
        assert logs==[1] and (dict(fresh)[M]&16)
        after=advance(fresh,1)
        assert audit.owner(after,16)==seam(S,M)
        writer.append({'incoming_a2':int(strong),'birth_a3':logs[0],'output_at_tip':1,
                       'a2_in_K':int(bool(dict(after)[seam(L,S)]&4))})
    four=0
    for w in product(range(16),repeat=3):
        base=R.named(w)
        post0=advance(base,0)
        for pos,b,pad in product(range(3),(16,32),(0,1)):
            pre=put(base,base[pos][0],w[pos]|b)
            after=advance(pre,pad)
            assert R.equal(tuple((u,v & ~48) for u,v in after),post0)
            before_idx=(pos-1)%3 if b==16 else pos
            end=seam(base[before_idx][0],base[(before_idx+1)%3][0])
            assert audit.owner(after,b)==end and audit.count(after,48^b)==0
            four+=1
    return {'native_empty':{'steps':18,'source_settings':2,'padding_settings':2,'births':0},
            'after_diagnostic_conversion':names+[names[0]],'replayed_steps':18,
            'single_quantum_background_cases':four,'q03_generic_writer':writer}

if __name__=='__main__':
    memory_file=BASE/'donor'/'memory.py'
    print(json.dumps({'receiver_sha256':hashlib.sha256(memory_file.read_bytes()).hexdigest(),
                      'add':verify_add(),'q04':receiver_tests(),'mounted_q04':mounted_tests()},indent=2,ensure_ascii=False))
