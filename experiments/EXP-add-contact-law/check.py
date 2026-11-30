"""Autonomous contact candidate, two published ADD controls and a heat-bath spectrum."""
import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
ledger = runpy.run_path(str(HERE.parent/'EXP-add-port-energy'/'check.py'))
R, energy, shell = ledger['R'], ledger['energy'], ledger['shell_map']
LIMIT = 12  # maximum length of a primitive matter block eligible to flip


def pieces(x):
    """A split or merged 12 is one tile. Recover the same primitive names on either side."""
    n=len(x)
    starts={i for i in range(n) if x[i][1]&3 == 1 and x[(i+1)%n][1]&3 == 2}
    begin=1 if n-1 in starts else 0
    used=0
    while used<n:
        i=(begin+used)%n
        u,s=x[i]
        if i in starts:
            v,t=x[(i+1)%n]
            yield ((u,s),(v,t)), True
            used+=2
        else:
            yield ((u,s),), s&3 == 3
            used+=1


def block_step(block, ring, policy, *, shell_for_cost=shell):
    old=[site for nodes,_ in block for site in nodes]
    candidates=[nodes for nodes,active in block if active]
    size=len(block)
    if (not candidates or size+len(candidates)>LIMIT or (ring and size<4)
            or len({len(nodes) for nodes in candidates})!=1):
        return old
    merging=len(candidates[0])==2
    seam={i for i,(_,active) in enumerate(block) if active}
    cost={i:1 for i in seam}
    # Final matter on each tile; its outgoing edge crosses the deleted right child.
    for j in range(size if ring else max(0,size-3)):
        window=[(j+d)%size for d in range(4)]
        if not all((i in seam or block[i][0][0][1]&1) for i in window):
            continue
        edges=[k for k in range(3) if window[k] in seam]
        if edges:
            if policy=='middle':
                pick=min(edges,key=lambda k:(abs(k-1),k))
            else:
                pick=edges[0] if policy=='first' else edges[-1]
            cost[window[pick]]-=1
    out=[]
    for i,(nodes,active) in enumerate(block):
        if not active:
            out.extend(nodes)
            continue
        mapping=shell_for_cost(cost[i])
        u,s=nodes[0]
        if merging:
            v,t=nodes[1]
            src=(s>>2)|(t&12)
            if src not in mapping:
                return old
            out.append((R['join'](u,v),3|(mapping[src]<<2)))
        else:
            reverse={b:a for a,b in mapping.items()}
            if s>>2 not in reverse:
                return old
            src=reverse[s>>2]
            out.extend([(R['left'](u),1|((src&3)<<2)),(R['right'](u),2|(src&12))])
    return out


def contact(x,policy='middle',*,step=block_step):
    tiles=list(pieces(x))
    zeros=[i for i,(nodes,active) in enumerate(tiles) if not active and nodes[0][1]&3==0]
    if not zeros:
        return tuple(step(tiles,True,policy))
    start=zeros[0]
    out=[]
    block=[]
    for nodes,active in tiles[start:]+tiles[:start]:
        if not active and nodes[0][1]&3==0:
            out.extend(step(block,False,policy))
            block=[]
            out.extend(nodes)
        else:
            block.append((nodes,active))
    out.extend(step(block,False,policy))
    return tuple(out)


def contact_controls(max_length):
    counts=Counter()
    def check(x):
        y=contact(x)
        f=R['transport'](y,2)
        counts['states']+=1
        counts['moved']+= len(y)!=len(x)
        def rename(name):
            if name[0]=='atom':
                return ('atom',1000-3*name[1])
            return (name[0],*(rename(child) for child in name[1:]))
        def relabel(ring):
            return tuple((rename(name),value) for name,value in ring)
        counts['violations']+=not (R['equal'](contact(relabel(x)),relabel(y)) and R['equal'](contact(y),x) and energy(R['word'](f))==energy(R['word'](x))
                   and R['equal'](contact(R['transport'](f,2,True)),x)
                   and R['equal'](contact(x[1:]+x[:1]),y))
    for n in range(1,max_length+1):
        for w in product(range(16),repeat=n):
            check(R['named'](w))
    # Exhaust all radiation decorations of the two contacts; include reverse and two separated blocks.
    examples={}
    base=(1,1,1,2,1,2)
    for a,b in product(range(16),repeat=2):
        w=(1,1,1|((a&3)<<2),2|(a&12),1|((b&3)<<2),2|(b&12))
        x=R['named'](w)
        check(x)
        if (a,b) in ((0,0),(1,1),(3,3)):
            examples[str((a,b))]={}
            for policy in ('first','middle','last'):
                y=contact(x,policy)
                examples[str((a,b))][policy]=R['word'](y)
                assert R['equal'](contact(y,policy),x)
    for w in ((0,1,2,0,1,2),base+(0,1,2,0), (0,3,1,2,0),(0,1,2)+(1,)*13):
        check(R['named'](w))
    return dict(counts),examples


def mirror(s):
    return ((s&5)<<1)|((s&10)>>1)


# Fig. 15, top left -> bottom left -> bottom right -> top right. Other lane z is free.
DR={}
for z in (0,1):
    cycle=[2|8*z,1|4*z,9|4*z,6|8*z]
    DR.update(zip(cycle,cycle[1:]+cycle[:1]))
DL={mirror(x):mirror(y) for x,y in DR.items()}


def collision(w,inverse=False):
    passes=[(DR,-1),(DL,1)]
    if inverse:
        passes=[({v:k for k,v in table.items()},offset) for table,offset in reversed(passes)]
    for table,offset in passes:
        w=tuple((s&~15)|table.get(s&15,s&15) if w[(i+offset)%len(w)]&3==3 else s
                for i,s in enumerate(w))
    return w


def clump_energy(w):
    n=len(w)
    return sum(bool(s&1)*(w[(i+1)%n]&3==3)+bool(s&2)*(w[(i-1)%n]&3==3)
               -bool(s&4)-bool(s&8) for i,s in enumerate(w))


def geometry_interaction(x, padding):
    """Third lane I, protected by the occupied lower lanes on the tested neighbourhood."""
    n=len(x)
    def clear(i,width):
        return all((x[j % n][1] & 15)==0 for j in range(i-padding,i+width+padding))
    starts={i for i,(_,s) in enumerate(x) if n>1 and s==16 and
            x[(i+1)%n][1]==32 and clear(i,2)}
    begin=1 if n-1 in starts else 0
    used=0
    y=[]
    while used<n:
        i=(begin+used)%n
        u,s=x[i]
        if i in starts:
            v=x[(i+1)%n][0]
            y.append((R['join'](u,v),48))
            used+=2
        else:
            if s==48 and clear(i,1):
                y.extend(((R['left'](u),16),(R['right'](u),32)))
            else:
                y.append((u,s))
            used+=1
    return tuple(y)


def three_lane(w, padding):
    x=R['named'](w)
    d=tuple((name,v) for (name,_),v in zip(x,collision(w)))
    geom=geometry_interaction(d,padding)
    y=R['transport'](geom,3)
    unpack=geometry_interaction(R['transport'](y,3,True),padding)
    back=tuple((name,v) for (name,_),v in zip(unpack,collision(R['word'](unpack),True)))
    valid=R['equal'](x,back) and clump_energy(w)==clump_energy(R['word'](y))
    return R['word'](y),valid


def donor_control(nmax):
    errors=changed=total=0
    for n in range(2,nmax+1):
        for w in product(range(16),repeat=n):
            d=collision(w)
            y=R['word'](R['transport'](R['named'](d),2))
            errors+=collision(d,True)!=w or clump_energy(w)!=clump_energy(y)
            changed+=sum(ledger['occupations'](w)[2:])!=sum(ledger['occupations'](y)[2:])
            total+=1
    w=(3,1,0,0,0,0)
    d=collision(w)
    y=R['word'](R['transport'](R['named'](d),2))
    # I3 witnesses with an entirely clear neighbourhood, or matter on the actual merge site.
    # In these preparations the article's empty-neighbourhood condition is unambiguous.
    before=(0,16,32,0,0,0)
    dirty=(0,17,32,0,0,0)
    samples=[product(range(64),repeat=2),product((0,1,2,3,4,8,16,17,32,34,48,49),repeat=3)]
    checked=bad=0
    for batch in samples:
        for sample in batch:
            for padding in (0,1):
                checked+=1
                bad+=not three_lane(sample,padding)[1]
    near=(0,1,16,32,0,0)
    return dict(inputs=total,errors=errors,emission_or_absorption=changed,
                QD_before=w,D=d,QD_after=y,HX_change=energy(y)-energy(w),
                I3_empty=three_lane(before,1)[0],I3_occupied=three_lane(dirty,1)[0],
                I3_checks=checked,I3_failures=bad,near_lengths=[len(three_lane(near,k)[0]) for k in (0,1)])


def spectrum():
    words=[tuple((i>>k)&1 for k in range(8)) for i in range(256)]
    energies=np.array([ledger['n4'](w) for w in words])
    rows={}
    for beta in (0.5,1.0):
        generator=np.zeros((256,256))
        for i in range(256):
            for k in range(8):
                j=i^(1<<k)
                rate=1/(1+math.exp(beta*(int(energies[j])-int(energies[i]))))
                generator[i,j]=rate
                generator[i,i]-=rate
        s=np.exp(-beta*energies/2)
        sym=s[:,None]*generator/s[None,:]
        vals,vecs=eigh(sym,subset_by_index=(254,255))
        resid=np.max(abs(sym@vecs-vecs*vals))
        rows[str(beta)]=dict(gap=-vals[0],inverse_gap=-1/vals[0],stationary=vals[1],
                              residual=resid,symmetry_error=np.max(abs(sym-sym.T)))
    return rows


def main(profile):
    deep=profile=='deep'
    counts,examples=contact_controls(4 if deep else 3)
    donor=donor_control(4 if deep else 3)
    rates=spectrum()
    rich=examples['(3, 3)']
    checks=dict(autonomous_inverse_and_energy=counts['violations']==0 and counts['moved']>0,
        empty_refused=all(len(w)==6 for w in examples['(0, 0)'].values()),
        three_allocations=len(set(rich.values()))==3 and all(len(w)==4 for w in rich.values()),
        radiation_selects_contact=len(examples['(1, 1)']['middle'])==4 and len(examples['(1, 1)']['first'])==6,
        QD_clump_and_inverse=donor['errors']==0 and donor['emission_or_absorption']>0 and donor['HX_change']==1,
        I3_gate=len(donor['I3_empty'])==5 and len(donor['I3_occupied'])==6 and donor['I3_failures']==0 and donor['near_lengths']==[5,6],
        spectrum=abs(rates['1.0']['gap']-0.790029)<5e-7 and abs(rates['1.0']['inverse_gap']-1.265776)<5e-7 and
            all(max(abs(r['stationary']),r['residual'],r['symmetry_error'])<1e-12 for r in rates.values()))
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()},contact=counts,
                          radiation_on_111212=examples,donor=donor,spectrum=rates,
                          dependencies={'numpy':np.__version__, 'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),required=True)
    raise SystemExit(0 if main(p.parse_args().profile) else 1)
