"""Reversible evolution of matter and a named second-channel register on a quiet ring."""
from functools import lru_cache
from prepare import add

MAT, OUT, BACK = 1, 8, 4


def occupied(ring, port):
    return frozenset(name for name,word in ring if word & port)


def direction_swap(ring):
    return tuple((u,(w & 3) | ((w & OUT)>>1) | ((w & BACK)<<1)) for u,w in ring)


def flip_from_neighbour(ring):
    return tuple((u,w ^ (OUT if ring[i-1][1]&MAT else 0)) for i,(u,w) in enumerate(ring))


def cross_swap(ring):
    # Disjoint wire pairs M_j <-> A_(j-1). Graph is fixed during the gates.
    n = len(ring)
    return tuple((u, (w & ~(MAT|BACK)) | (BACK if ring[i-1][1]&MAT else 0)
                    | (MAT if ring[(i+1)%n][1]&BACK else 0))
                 for i,(u,w) in enumerate(ring))


def unwrite(ring):
    first = cross_swap(ring)
    onsite = tuple((u, w ^ (MAT if w&BACK else 0)) for u,w in first)
    return cross_swap(onsite)


def same_time_hits(ring):
    return sum(bool(ring[i-1][1]&MAT and ring[(i+1)%len(ring)][1]&MAT) for i in range(len(ring)))


def native_step(ring):
    assert add.equal(add.interact(ring,(1,-1)),ring)
    return add.forward(ring,(1,-1))


def block(ring, erase=True, trace=None):
    written = flip_from_neighbour(ring)
    mid_out = native_step(written)
    mid_back = direction_swap(mid_out)
    end = native_step(mid_back)
    instant = same_time_hits(written) + same_time_hits(mid_back)
    delayed = sum(bool(w&BACK and end[(i+1)%len(end)][1]&MAT) for i,(_,w) in enumerate(end))
    clean = unwrite(end) if erase else end
    assert occupied(clean,MAT)==occupied(end,MAT)
    result = direction_swap(clean)
    if trace is not None:
        for stage, state, port in (("ready",ring,OUT),("write",written,OUT),
                                   ("F1",mid_out,OUT),("turn",mid_back,BACK),
                                   ("F2_and_phase",end,BACK),("after_three_gates",clean,BACK),
                                   ("ready_next",result,OUT)):
            trace.append(dict(stage=stage, memory_port="b2" if port==OUT else "a2",
                              material=sorted(occupied(state,MAT)),memory=sorted(occupied(state,port))))
    return result, instant, delayed


def named(length, mat_mask, mem_mask=0):
    return add.named(tuple((MAT if mat_mask>>i&1 else 0) | (OUT if mem_mask>>i&1 else 0)
                           for i in range(length)))


def mask(ring, port):
    sites=occupied(ring,port)
    assert all(u[0]=="atom" for u in sites)
    return sum(1<<u[1] for u in sites)


@lru_cache(maxsize=None)
def trajectory(length, mat_mask, steps, erase_last):
    ring=named(length,mat_mask)
    events=[]
    for t in range(0,steps,2):
        ring,h0,h1=block(ring, erase=(erase_last or t+2<steps))
        material=mask(ring,MAT)
        events.append((h0,h1,material&1,material.bit_count()-(material&1)))
        if erase_last or t+2<steps:
            assert mask(ring,OUT)==0
    return (mask(ring,MAT),mask(ring,OUT)),tuple(events)


def native_straight(length):
    endpoints=[]
    for j in range(length):
        original=named(length,1,1<<j)
        ends=occupied(native_step(native_step(original)),OUT)
        assert len(ends)==1
        endpoints.append(next(iter(ends))[1])
    return endpoints


def left_shift(x,n):
    return ((x<<1)&((1<<n)-1))|(x>>(n-1))


def right_shift(x,n):
    return (x>>1)|((x&1)<<(n-1))


def bit_block(a,m,n):
    written=m^left_shift(a,n)
    # Two Q steps with a single direction change; arrays on the second slice
    # start at the next atomic name. Express both fields on the original names.
    a_end=left_shift(right_shift(right_shift(a,n),n),n)
    m_end=left_shift(right_shift(written,n),n)
    a,m=right_shift(m_end,n),left_shift(a_end,n)
    a ^= m
    return right_shift(m,n),left_shift(a,n)


def verify_permutation(length):
    basis_size=1<<length
    native_checks=0
    for a in range(basis_size):
        for m in range(basis_size):
            ao,mo=bit_block(a,m,length)
            assert (ao,mo)==(right_shift(a,length),m)
            if length==4 or (a+7*m)%127==0:
                output,_,_=block(named(length,a,m))
                assert (mask(output,MAT),mask(output,OUT))==(ao,mo)
                native_checks+=1
    return dict(dimension=basis_size**2, named_comparisons=native_checks)
