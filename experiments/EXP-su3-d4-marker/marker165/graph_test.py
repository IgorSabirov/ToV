"""Exact graph contrasts and centre-stripe Wilson controls. Only inputs: the preregistration."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
REG = ROOT / "SU3-165-registration.json"
LOCK = "ceb989fb0255e1b4a3cc428ee635cd52f1767d0fabc6e8a7e343e18b3245e56d"
def registration():
    b = REG.read_bytes()
    if hashlib.sha256(b).hexdigest() != LOCK:
        raise ValueError("Registration hash changed")
    return json.loads(b)

def windows(w, n):
    return [tuple(w[(i+j)%len(w)] for j in range(n)) for i in range(len(w))]

def count_h6(w):
    return sum(len(set(b))==1 for b in windows(w,6))

def count_alt(w):
    return sum(a==c and b==d and a!=b for a,b,c,d in windows(w,4))

def penultimate_singleton_pairs(w):
    return sum(all(w[(i+j)%len(w)]!=w[(i+j+1)%len(w)] for j in range(3)) for i in range(len(w)))

def partitions(seq):
    if not seq:
        yield ()
        return
    x, *rest = seq
    for part in partitions(rest):
        yield ((x,),)+part
        for j in range(len(part)):
            yield part[:j]+((x,)+part[j],)+part[j+1:]

def k4(counts):
    from math import factorial, prod
    n = sum(counts.values())
    ans=F(0)
    for a,b in permutations(range(3),2):
        word=(a,b,a,b)
        moms={}
        for mask in range(1,16):
            block=tuple(i for i in range(4) if mask>>i&1)
            moms[block]=F(sum(v for x,v in counts.items() if all(x[i]==word[i] for i in block)),n)
        for part in partitions(list(range(4))):
            m=len(part)-1
            ans+=(-1)**m*factorial(m)*prod(moms[tuple(sorted(block))] for block in part)
    return ans

def pooled_tables(w):
    c=Counter()
    for p in permutations(range(3)):
        for s in (w,w[::-1]):
            c.update(tuple(p[i] for i in quad) for quad in windows(s,4))
    return c

def orbit_repr(w):
    return min(base[j:]+base[:j] for base in (w,w[::-1]) for j in range(len(w)))

def correlations(w):
    return tuple(sum(w[i]==w[(i+j)%len(w)] for i in range(len(w))) for j in range(1,len(w)//2+1))

def check_three(a,b):
    n=len(a)
    for j,k in product(range(n), repeat=2):
        def table(w):
            return Counter((w[i],w[(i+j)%n],w[(i+k)%n]) for i in range(n))
        if table(a)!=table(b):
            raise ValueError(f"Different three-deck at offsets {j},{k}")

def graph(w):
    q=k4(Counter(windows(w,4)))
    sym=k4(pooled_tables(w))
    for p in permutations(range(3)):
        rel=tuple(p[i] for i in w)
        for x in (rel,rel[::-1]):
            assert {count_h6(x[i:]+x[:i]) for i in range(len(x))}=={count_h6(w)}
            assert {count_alt(x[i:]+x[:i]) for i in range(len(x))}=={count_alt(w)}
            assert k4(Counter(windows(x,4)))==q
    assert count_alt(w)==penultimate_singleton_pairs(w)
    return dict(h6_count=count_h6(w), adjacent_singleton_domain_pairs=count_alt(w),
                six_equal=str(F(count_h6(w),len(w))),raw_alternating=str(F(count_alt(w),len(w))),
                k4_one_line=str(q),k4_after_averaging_colour_and_orientation=str(sym))

def family(a,b):
    dihedral=set()
    for half in product((1,2), repeat=12):
        other=tuple(3-s for s in half)
        dihedral.add(orbit_repr(half+other))
    groups=defaultdict(list)
    for w in sorted(dihedral):
        groups[correlations(w)].append(w)
    classes=Counter()
    examples={}
    excluded={orbit_repr(a),orbit_repr(b)}
    full_pairs=0
    for g in groups.values():
        for u,v in combinations(g,2):
            check_three(u,v)
            full_pairs+=1
            if u in excluded or v in excluded:
                continue
            h=count_h6(u)-count_h6(v)
            k=count_alt(u)-count_alt(v)
            label=("same_both" if h==0 and k==0 else "h_tie_only" if h==0 else
                   "k_tie_only" if k==0 else "concordant" if h*k>0 else "reversed")
            classes[label]+=1
            if label not in examples:
                delta=k4(Counter(windows(u,4)))-k4(Counter(windows(v,4)))
                assert delta==F(k,24)
                examples[label]=dict(u=''.join(map(str,u)),v=''.join(map(str,v)),
                        h6_counts=[count_h6(u),count_h6(v)],alternation_counts=[count_alt(u),count_alt(v)],delta_k4=str(delta))
    return dict(raw_words=2**12,dihedral_representatives=len(dihedral),distinct_three_decks=len(groups),
                matched_unordered_pairs_including_development=full_pairs,
                independent_pairs=sum(classes.values()),pairs_excluding_development=dict(classes),examples=examples)

def stripe(w,nt,ns,stride,flux):
    import numpy as np
    # Each link is z^q I3. All centre arithmetic is integer mod 3.
    assert ns%3==0 and ns==24*stride
    links=np.zeros((nt,ns,ns,ns,4),dtype=np.int8)
    labels=np.repeat(w,stride)
    links[0,...,0]=labels[:,None,None]
    if flux:
        links[...,3]=np.arange(ns,dtype=np.int8)[None,None,:,None]%3
    nsites=nt*ns**3
    total=0
    for mu,nu in combinations(range(4),2):
        q=(links[...,mu]+np.roll(links[...,nu],-1,axis=mu)
                -np.roll(links[...,mu],-1,axis=nu)-links[...,nu])%3
        total+=int(3*np.count_nonzero(q==0)-nsites)
    P=F(total,12*nsites)
    polyakov=links[...,0].sum(axis=0)%3
    assert (polyakov==labels[:,None,None]).all()
    counts=Counter()
    for j in range(3):
        code=np.zeros(polyakov.shape,dtype=np.int16)
        for t in range(4):
            code=3*code+np.roll(polyakov,-t*stride,axis=j)
        bins=np.bincount(code.ravel(),minlength=81)
        counts.update({k:int(n) for k,n in zip(product(range(3),repeat=4),bins) if n})
    return dict(mean_plaquette=str(P),pooled_K4=str(k4(counts)))

def run():
    a,b=(tuple(map(int,w)) for w in registration()['words'].values())
    check_three(a,b)
    gA,gB=map(graph,(a,b))
    assert F(gA["k4_one_line"])-F(gB["k4_one_line"])==F(1,12)
    assert F(gA["k4_after_averaging_colour_and_orientation"])-F(gB["k4_after_averaging_colour_and_orientation"])==F(1,12)
    controls={}
    for nt,ns,stride in ((4,24,1),(8,48,2)):
        r={key:[stripe(w,nt,ns,stride,f) for f in (False,True)] for key,w in (("A",a),("B",b))}
        for k in r:
            assert F(r[k][0]['mean_plaquette'])-F(r[k][1]['mean_plaquette'])==F(1,4)
            assert r[k][0]['pooled_K4']==r[k][1]['pooled_K4']
        assert r['A'][0]['mean_plaquette']==r['B'][0]['mean_plaquette']
        assert F(r['A'][0]['pooled_K4'])-F(r['B'][0]['pooled_K4'])==F(1,36)
        controls[f'{nt}x{ns}^3']=r
    return dict(lock=LOCK,n_offset_pairs_checked=24**2,A=gA,B=gB,family=family(a,b),centre_stripe_controls=controls)

if __name__=='__main__':
    report=run()
    (ROOT/'graph_results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
