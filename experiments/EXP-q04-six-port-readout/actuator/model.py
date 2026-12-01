"""Fixed QD on a finite periodic ring, or on an infinite line with finite initial support."""
from contact import DR, DL


def prepare(seed, gap, mask):
    w={24+i:int(code,16) for i,code in enumerate(seed) if code!='0'}
    tags={}
    for j,pos in enumerate((32,32+gap),1):
        if mask & (1<<(j-1)):
            assert not w.get(pos,0)&1
            w[pos]=w.get(pos,0)|1
            tags[j]=(pos,1)
    return w,tags


def local_step(w,tags,n=None):
    def at(i):
        return i if n is None else i%n
    # Both directional substeps preserve the set of clumps, hence this fixed control set.
    clumps={x for x,v in w.items() if v&3==3}
    out={}
    for x,v in w.items():
        p=DR.get(v,v) if at(x-1) in clumps else v
        v2=DL.get(p,p) if at(x+1) in clumps else p
        out[x]=v2
    moved={}
    for x,v in out.items():
        if v&10:
            moved[x]=moved.get(x,0)|(v&10)
        if v&5:
            dest=at(x-1)
            moved[dest]=moved.get(dest,0)|(v&5)
    newtags={}
    for label,(x,leg) in tags.items():
        assert w[x]&leg
        v=out[x]
        if not v&leg:
            leg=3-leg
        dest=x if leg==2 else at(x-1)
        assert moved.get(dest,0)&leg
        newtags[label]=(dest,leg)
    return moved,newtags,out


def trace(seed,gap,mask,steps,n=None):
    w,tags=prepare(seed,gap,mask)
    for t in range(steps+1):
        z,newtags,out=local_step(w,tags,n)
        yield t,w,tags,out
        w,tags=z,newtags


def written(w,pos):
    return w.get(pos,0)&10==2

