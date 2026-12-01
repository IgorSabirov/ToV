"""Use the archived BH1 and Q04 rules. Separate, explicitly added polarization transport."""
import math
import sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import reference as ref

r=ref.r
EPS=(1,-1)
contact=ref.source_functions('q03',{'anchor','coordinate','hosts','contact'},
                             {'cache':cache,'HALF':F(1,2)})['contact']


def at(ring,mark):
    return ref.hosts(ring,(mark,))[0]


def seed(n,rotation):
    x=r.named((1,2,0,1)+(0,)*(n-5)+(12,))
    return x[rotation:]+x[:rotation]


def shutter(x,n,d,u):
    src=(n-1,F(1,2))
    aux=(3,F(1,8))
    other=(3,F(7,8))
    s,a,v=(at(x,m) for m in (src,aux,other))
    assert [z for z,w in x][([z for z,w in x].index(a)+1)%n]==v
    assert dict(x)[s]==4 and dict(x)[a]==1
    y,count_s=contact(x,(src,),(4,),(not d,),False)
    w=ref.encode(y,'W')
    z,count_u=contact(w,(other,),(4,),(not u,),False)
    out=ref.encode(z,'W')
    truth=ref.set_word(ref.set_word(x,s,4*d),a,u)
    assert r.equal(out,truth) and count_s==[1-d] and count_u==[1-u]
    return out


def first(x,n,box,mode):
    half=r.interact(x,EPS)
    if mode=='source_control':
        mid,_=ref.input_cycle(half,at(half,(n-1,F(7,8))),box,ref.LOCAL)
    else:
        mid=half if mode=='D_off' else ref.encode(half,'D')
        u=at(mid,(3,F(1,8)))
        value=dict(mid)[u]
        out,_,over=box.step(value if mode!='inlet_off' else 0)
        assert not over and out==(0 if mode=='inlet_off' else value)
    q=r.transport(mid,2)
    assert r.equal(q,r.forward(x,EPS)) and not box.inlet
    assert dict(q)[at(q,(n-1,F(1,2)))]==12
    return q


def pulse(n,rotation,d,u,mode):
    x=seed(n,rotation)
    box=ref.Readout()
    first_q=first(x,n,box,mode)
    half=r.interact(first_q,EPS)
    half=shutter(half,n,d,u)
    m=at(half,(n-1,F(7,8)))
    if mode=='reader_off':
        half=ref.set_word(half,m,dict(half)[m]&~2)
    if mode=='source_control':
        after,_=ref.input_cycle(half,m,box,ref.LOCAL)
    else:
        after=half if mode=='D_off' else ref.encode(half,'D')
        a=at(after,(3,F(1,8)))
        old=dict(after)[a]
        out,_,over=box.step(old if mode!='inlet_off' else 0)
        assert not over
        if mode!='inlet_off':
            after=ref.set_word(after,a,out)
    final=r.transport(after,2)
    k=at(final,(n-1,F(1,2)))
    value=dict(final)[k]
    assert value&8 and box.inlet==box.cells[1].incoming
    return int(bool(value&4)),box.cells[1].incoming


def polarization(theta,bit):
    a,b=math.cos(theta),math.sin(theta)
    return (-b,a) if bit else (a,b)


def probability_one(theta,psi):
    if psi is None:
        return None
    h=polarization(theta,1)
    return (h[0]*psi[0]+h[1]*psi[1])**2


def follow_I(ring,new,spins):
    """On these preparations each marked site is unchanged or splits.
    The same input port determines the occupied output daughter."""
    before=dict(ring)
    after=dict(new)
    updated={}
    for (name,mask),psi in spins.items():
        assert before[name]&mask
        options=[u for u in (name,r.left(name),r.right(name)) if u in after and after[u]&mask]
        assert len(options)==1
        updated[options[0],mask]=psi
    return updated


def follow_Q(ring,new,spins):
    names=[u for u,_ in ring]
    updated={}
    for (name,mask),psi in spins.items():
        i=names.index(name)
        left=(i-1 if mask in (1,4) else i)%len(names)
        target=ref.seam(names[left],names[(left+1)%len(names)])
        assert dict(new)[target]&mask
        updated[target,mask]=psi
    return updated


def spin(n,rotation,d,u,theta):
    x=seed(n,rotation)
    spins={(('atom',n-1),4):polarization(theta,d),(('atom',3),1):polarization(theta,u)}
    box=ref.Readout()
    # The pure states live in additional two-dimensional spaces. Their components are never
    # passed to the scalar BH1, ADD or Q04 engines. The prepared slots are both occupied.
    data=[None]*6
    history=[]
    for cycle in (1,2):
        half=r.interact(x,EPS)
        spins=follow_I(x,half,spins)
        post=ref.encode(half,'D')
        for (name,bit) in spins:
            assert dict(post)[name]&bit  # for these traces D preserves every prepared spin slot
        addr=at(post,(3,F(1,8)))
        local=dict(post)[addr]
        old,_,extra=box.step(local)
        assert not extra
        if local&8:
            # New hypothesis: identity on the spin in this occupied-to-empty Q04 exchange.
            assert data[0] is None and (addr,1) in spins
            data[0]=spins.pop((addr,1))
        data=[None]+data[:-1]
        assert bool(data[1])==bool(box.cells[1].incoming)
        after=ref.set_word(post,addr,old)
        q=r.transport(after,2)
        spins=follow_Q(after,q,spins)
        history.append((half,post,after,q,box.inlet,box.cells[1].incoming))
        x=q
    k=at(x,(n-1,F(1,2)))
    result=[]
    for psi in (spins[k,4],data[1]):
        p=probability_one(theta,psi)
        cross=probability_one(theta+math.pi/4,psi)
        assert min(abs(p),abs(1-p))<1e-12 and abs(cross-0.5)<1e-12
        result.append(round(p))
    return tuple(result),repr(history)
