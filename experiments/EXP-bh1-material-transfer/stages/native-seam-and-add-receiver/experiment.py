"""Named R130 launch, fixed common seam, and controls. Python 3.11+, standard library."""
import ast
import hashlib
import json
import sys
from collections import deque
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from pathlib import Path

BASE = Path(__file__).resolve().parent / "base"
sys.path.insert(0, str(BASE))
import check as old

r = old.r
EPS = (1,-1)
DIAGNOSTIC = "XWTWDTW"
FOUR = tuple(product((0,1), repeat=2))


def funcs(path,names,env):
    body = ast.parse(path.read_bytes()).body
    part = [v for v in body if isinstance(v,ast.FunctionDef) and v.name in names]
    assert len(part) == len(names)
    exec(compile(ast.Module(part,[]),str(path), "exec"),env)
    return env


energy = BASE / "donor/port_energy.py"
data = energy.read_bytes()
assert hashlib.sha1(b"blob " + str(len(data)).encode()+b"\0"+data).hexdigest() == "e162f6c0be13a47258ce0d5dbfdccaeab84780e3"
rules = funcs(BASE/"donor/add3.py",{"pieces","block_step","contact","geometry_interaction"},
              {"R":vars(r),"LIMIT":12,"shell":funcs(energy,{"shell_map"},{})["shell_map"]})


def rot(x,k):
    return x[k:]+x[:k]


def launch(n, labels=None, offset=0):
    labels = tuple(range(n)) if labels is None else labels
    C = ("atom",labels[-1])
    start = rot(tuple((("atom",i),w) for i,w in zip(labels,(1,2)+(0,)*(n-3)+(12,),strict=True)),offset)
    mark = labels[-1],Fraction(7,8)
    box = old.Readout()
    half = r.interact(start,EPS)
    first = r.transport(half,2)
    assert r.equal(first,r.forward(start,EPS))
    h = old.seam(r.left(C),r.right(C))
    assert dict(first)[h] == 12
    fixed, = old.hosts(first,(mark,))
    word = dict(first)[fixed]
    after, _, overflow = box.step(word)
    assert word == after == 1 and not overflow and not box.inlet
    second = r.interact(first,EPS)
    L,S = r.left(h),r.right(h)
    k = [u for u,_ in second].index(L)
    aligned = rot(second,k)
    expected = (8,4,3)+(0,)*(n-3)
    assert r.word(aligned) == expected and aligned[1][0] == S
    M, = old.hosts(aligned,(mark,))
    assert M == aligned[2][0]
    J = old.seam(S,M)
    observed, = old.hosts(r.transport(second,2),(mark,))
    assert J == observed
    return aligned, J, mark


def cuts(ring,c,d,park=False):
    vals = list(ring)
    for i,w in ((1,4*d),(2,1+2*c)):
        vals[i] = vals[i][0],w
    if park:
        assert vals[3][1] == 0
        vals[3] = vals[3][0], (4 if not d else 0) | (2 if not c else 0)
        for bit in (1,2,4,8):
            assert sum(bool(w&bit) for _,w in ring) == sum(bool(w&bit) for _,w in vals)
    return tuple(vals)


def raw_word(ring, J):
    native = r.transport(ring,2)
    v = dict(native)[J]
    assert v == ((ring[1][1]&10) | (ring[2][1]&5))
    return v


def probes(ring,J,c,d):
    D = old.encode(ring,"D")
    controls = [rules["contact"](ring,policy) for policy in ("first","middle","last")]
    controls += [rules["geometry_interaction"](D,width) for width in (0,1)]
    assert r.equal(ring,D) and all(r.equal(ring,s) for s in controls)
    q = raw_word(ring,J)
    inverse = dict(r.transport(ring,2,True))[J]
    turned = raw_word(old.encode(ring,"R"),J)
    assert (q,inverse,turned) == (1,4*d+2*c,2*d+4*c)
    literal = old.Readout()
    after,_,spill = literal.step(q)
    assert after == 1 and not spill and literal.inlet == literal.cells[1].incoming == 0
    return [q,raw_word(D,J),raw_word(controls[0],J),inverse,turned]


def local_positive(n,labels,offset,c,d):
    """Both phases take the SAME complete echo, letting the donor read its normal word at M."""
    seed = rot(tuple((("atom",i),w) for i,w in zip(labels,(1,2)+(0,)*(n-3)+(12,),strict=True)),offset)
    mark = labels[-1],Fraction(7,8)
    box = old.Readout()
    for t in (1,2):
        half = r.interact(seed,EPS)
        M, = old.hosts(half,(mark,))
        if t==2:
            k = next(i for i,(_,w) in enumerate(half) if w&8)
            half = cuts(rot(half,k),c,d)
        restored,_ = old.input_cycle(half,M,box,old.LOCAL)
        if t==1:
            assert not box.inlet and r.equal(restored,half)
        else:
            assert box.inlet == box.cells[1].incoming == c*d
            expected = old.set_word(half,half[1][0],0) if c*d else half
            assert r.equal(restored,expected)
        seed = r.transport(restored,2)
    k = old.seam(half[0][0],half[1][0])
    assert dict(seed)[k] == 8+4*(d-c*d)


def endpoint_program(ring,J):
    states = [ring]
    for op in DIAGNOSTIC:
        states.append(old.encode(states[-1],op))
    y = states[-1]
    return raw_word(y,J),states


def compare_geometry(n):
    ring,J,_ = launch(n)
    rows = []
    for c,d in FOUR:
        x = cuts(ring,c,d)
        y,stages = endpoint_program(x,J)
        without = raw_word(old.encode(x,DIAGNOSTIC.replace("D","")),J)
        expected = 8*d + (1-c if n==4 else 1)
        assert y == expected and without == 1+8*d
        # Site-local output differences of the existing D in these snapshots.
        before,after = dict(stages[4]),dict(stages[5])
        changed = [i for i,(u,_) in enumerate(x) if before[u]!=after[u]]
        assert changed == ([3] if n==4 and c else [])
        box = old.Readout()
        box.step(y)
        assert box.inlet == int(bool(y&8) and bool(y&1))
        rows.append(dict(c=c,d=d,word=y,without_D=without,D_changed=changed,
                         literal_O0=box.inlet,stages=[r.word(s) for s in stages]))
    # Independently compare preparations differing only at the original S, stage by stage.
    for left,right in ((rows[0],rows[1]),(rows[2],rows[3])):
        for t,u in zip(left["stages"],right["stages"],strict=True):
            assert sum((v^w).bit_count() for v,w in zip(t,u,strict=True)) == 1
    return rows


@cache
def fixed_step(s,g):
    ring = tuple(enumerate(s))
    return r.word(old.encode(ring,g))


def fixed_orbit(n,c,d):
    start = (8,d*4,1+c*2)+(0,)*(n-3)
    todo = deque([start])
    seen = {start}
    outputs=set()
    nontrivial_D=0
    while todo:
        x = todo.popleft()
        outputs.add((x[1]&10)|(x[2]&5))
        for g in "WTXD":
            y = fixed_step(x,g)
            if g=="D" and x!=y:
                nontrivial_D += 1
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return dict(states=len(seen),readings=sorted(outputs),D_active_states=nontrivial_D)


def stronger_control(n,d):
    # Same command sequence in the runs with c=0 and c=1. Check every reachable pair.
    empty = (8,d*4,1)+(0,)*(n-3)
    full = (8,d*4,3)+(0,)*(n-3)
    todo=deque([(empty,full)])
    seen={(empty,full)}
    while todo:
        a,b=todo.popleft()
        assert tuple(i^j for i,j in zip(a,b)) == (0,0,2)+(0,)*(n-3)
        assert fixed_step(a,"D")==a and fixed_step(b,"D")==b
        for g in "WTXD":
            nxt=fixed_step(a,g),fixed_step(b,g)
            if nxt not in seen:
                todo.append(nxt)
                seen.add(nxt)
    return len(seen)


def auxiliary_receiver(n, mode, labels=None, offset=0):
    """Additional marked a1 on Z2. Apply the same I, D, local receiver, Q at both steps."""
    labels=tuple(range(n)) if labels is None else labels
    words=[1,2]+[0]*(n-3)+[12]
    words[3]=int(mode != "no_auxiliary")
    start=rot(tuple((("atom",i),v) for i,v in zip(labels,words,strict=True)),offset)
    C=("atom",labels[-1])
    H=old.seam(r.left(C),r.right(C))
    marker=(labels[3],Fraction(1,8))
    box=old.Readout()
    log=[]
    state=start
    for cycle in (1,2):
        half=r.interact(state,EPS)
        measured,=old.hosts(half,(marker,))
        if cycle==2:
            i=next(i for i,(u,w) in enumerate(half) if u==r.left(H))
            half=rot(half,i)
            S,M,U=[u for u,w in half[1:4]]
            assert measured==U and M==old.hosts(half,((labels[-1],Fraction(7,8)),))[0]
            assert r.word(half)[:4]==(8,4,3,words[3])
            if mode=="source_off":
                half=old.set_word(half,S,0)
            if mode=="reader_off":
                half=old.set_word(half,M,1)
            if mode=="a1_M_off":
                half=old.set_word(half,M,2)
        post_D=half if mode=="D_off" else old.encode(half,"D")
        value=dict(post_D)[measured]
        out,_,spill=box.step(0 if mode=="inlet_off" else value)
        assert not spill
        cap=box.inlet
        if mode!="inlet_off":
            post_D=old.set_word(post_D,measured,out)
        state=r.transport(post_D,2)
        if cycle==1:
            assert r.equal(state,r.forward(start,EPS)) and dict(state)[H]==12 and not cap
        else:
            assert raw_word(half,old.seam(S,M))==int(mode!="a1_M_off")
            assert dict(state)[old.seam(S,M)]==int(mode!="a1_M_off")
            K=old.seam(r.left(H),S)
            assert dict(state)[K]==8+4*int(mode!="source_off")
        log.append(dict(U_before=dict(half)[measured],U_after_D=value,O0=cap,O1=box.cells[1].incoming))
    activated=mode in ("on","source_off")
    assert log[-1]["O1"]==log[-1]["O0"]==activated
    for _ in range(5):
        box.step(0)
    assert box.cells[5].stored==activated
    return dict(cuts=log,word_K=dict(state)[K],last_stored=box.cells[5].stored)


def main():
    results={}
    for n in range(3,17):
        ring,J,_ = launch(n)
        base=[probes(cuts(ring,c,d),J,c,d) for c,d in FOUR]
        parked = None
        if n>=4:
            parked=[]
            for c,d in FOUR:
                x=cuts(ring,c,d,park=True)
                # Parking changes the input to other possible contacts; read D directly.
                native=raw_word(x,J)
                dq=raw_word(old.encode(x,"D"),J)
                rq=raw_word(old.encode(x,"R"),J)
                assert (native,dq,rq)==(1,1,2*d+4*c)
                parked.append([native,dq,rq])
        for c,d in FOUR:
            local_positive(n,tuple(range(n)),0,c,d)
        results[n]={"cuts":base,"parked":parked,"other_code":[row["word"] for row in compare_geometry(n)]}
    renamings=0
    for n in (3,4,5):
        for labels in permutations(range(n)):
            for offset in range(n):
                frame,J,_=launch(n,labels,offset)
                for c,d in FOUR:
                    assert probes(cuts(frame,c,d),J,c,d)==results[n]["cuts"][2*c+d]
                    local_positive(n,labels,offset,c,d)
                renamings+=1
    modes=("on","source_off","reader_off","a1_M_off","no_auxiliary","D_off","inlet_off")
    auxiliary={m:auxiliary_receiver(5,m) for m in modes}
    for n in range(5,17):
        labels=tuple(19-3*i for i in range(n))
        for k in range(n):
            for m in modes:
                assert auxiliary_receiver(n,m,labels,k)==auxiliary[m]
    orbits={}
    for n in (3,4,5,6):
        orbits[n]={f"{c}{d}":fixed_orbit(n,c,d) for c,d in FOUR}
        fixed_step.cache_clear()
    pairs={}
    for n in range(5,17):
        pairs[n]=[stronger_control(n,d) for d in (0,1)]
        assert pairs[n]==[42,168]
        fixed_step.cache_clear()
    print(json.dumps({"sizes":results,"label_rotation_cases":renamings,"orbits":orbits,
                      "auxiliary_receiver":auxiliary,"paired_orbits":pairs,"alternative_trace_n4":compare_geometry(4)},
                     ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
