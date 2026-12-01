import r130_reference as R


def b_through_I(ring, owners):
    """Follow the physical b legs through split and merge; labels never enter I,Q."""
    indices = {u:i for i,(u,w) in enumerate(ring)}
    result = {}
    for label,node in owners.items():
        idx = indices[node]
        w = ring[idx][1]
        prev,p = ring[idx-1]
        following,v = ring[(idx+1)%len(ring)]
        if w==3:
            target = R.right(node)
        elif w==12:
            target = R.left(node)
        elif (p,w)==(1,2):
            target = R.join(prev,node)
        elif (w,v)==(8,4):
            target = R.join(node,following)
        else:
            target = node
        result[label] = target
    return result


def a_through_I(ring,tags):
    moved = {}
    for i,(node,w) in enumerate(ring):
        if node not in tags:
            continue
        prev,p = ring[i-1]
        following,v = ring[(i+1)%len(ring)]
        if w==3:
            dest = R.left(node)
        elif w==12:
            dest = R.right(node)
        elif (w,v)==(1,2):
            dest = R.join(node,following)
        elif (p,w)==(8,4):
            dest = R.join(prev,node)
        else:
            dest = node
        moved[dest]=tags[node]
    return moved
