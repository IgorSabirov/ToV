"""Propagate replacements of oriented edges; only unequal stencils contribute."""
from inputs import adj, g, h, mul


def cycle_edges(rows):
    return {(row,rows[(i+1)%len(rows)][0]) for i,row in enumerate(rows)}


def cycle(edges):
    by_name = {row[0]:(row,nxt) for row,nxt in edges}
    assert len(by_name) == len(edges) and {n for _,n in edges} == set(by_name)
    start = min(by_name)
    u, rows = start, []
    while True:
        row,u = by_name.pop(u)
        rows.append(row)
        if u == start:
            break
    assert not by_name
    return tuple(rows)


def contexts(rows, offsets):
    return {tuple(rows[(i+j)%len(rows)] for j in offsets) for i in range(len(rows))}


def block(prev, current, following):
    u,s,a = current
    v,t,b = following
    if (prev[1],s) in g.MERGES:
        return ()
    if (s,t) in g.MERGES:
        return ((g.join(u,v),g.MERGES[s,t],None if a is None else mul(a,b)),)
    if s in g.SPLITS:
        l,r = g.SPLITS[s]
        return ((g.left(u),l,None if a is None else h),
                (g.right(u),r,None if a is None else mul(adj(h),a)))
    return (current,)


def interaction_edges(stencil):
    p,u,v,w,z = stencil
    own = block(p,u,v)
    if not own:
        return ()
    nxt = block(u,v,w) or block(v,w,z)
    return tuple((a,b[0]) for a,b in zip(own,(*own[1:],nxt[0]),strict=True))


def shifted(u,v):
    return g.join(g.right(u[0]),g.left(v[0])), (u[1]&10)|(v[1]&5), u[2]


def transport_edges(stencil):
    u,v,w = stencil
    return ((shifted(u,v),shifted(v,w)[0]),)


def lift(coarse_before, encoded_before, coarse_after, *, interaction):
    offsets, emit = (range(-1,4), interaction_edges) if interaction else (range(3), transport_edges)
    co, en = contexts(coarse_before,offsets), contexts(encoded_before,offsets)
    removed = {edge for words in co-en for edge in emit(words)}
    added = {edge for words in en-co for edge in emit(words)}
    base = cycle_edges(coarse_after)
    assert removed <= base
    return cycle((base-removed)|added), len(co & en)


def decorated(graph, fields=None):
    return tuple((n,s,fields[n] if fields is not None else None) for n,s in graph)


def bare(rows):
    return tuple((n,s) for n,s,_ in rows)


def predicted_track(graph, name, mid):
    rows = g.rotate(graph,name)
    p,u,v = rows[-1],rows[0],rows[1%len(rows)]
    if (p[1],u[1]) in g.MERGES:
        child = g.join(p[0],u[0])
    elif (u[1],v[1]) in g.MERGES:
        child = g.join(u[0],v[0])
    else:
        child = g.left(name) if u[1] in g.SPLITS else name
    here = g.rotate(mid,child)
    return child, shifted(here[0],here[1%len(here)])[0]


def arc_length(graph,path):
    labels = dict(graph)
    total = 0
    for u,v in zip(path,path[1:]):
        if (labels[u],labels[v]) not in g.MERGES:
            total += 2 if labels[u] in g.SPLITS else 1
    return total


def arc(graph,reader,length):
    rows = g.rotate(graph,reader)
    return tuple(rows[i%len(rows)][0] for i in range(length+1))
