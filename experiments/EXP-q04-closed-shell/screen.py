"""Refinement and serial service of one marked material triangle."""
from fractions import Fraction as F
from hashlib import sha256

ROOT = ((F(0),F(0)),(F(1),F(0)),(F(0),F(1)))


def mid(a,b):
    return tuple((x+y)/2 for x,y in zip(a,b))


def children(triangle):
    a,b,c = triangle
    ab,bc,ca = mid(a,b),mid(b,c),mid(c,a)
    return ((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca))


def twice_area(t):
    a,b,c = t
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def serve(frontier, acknowledge):
    # A single reunion discharges one patch. Children only enter the NEXT
    # queue. The shell actuator sees end of queue, never depth or target count.
    next_frontier = []
    stamp = sha256()
    count = 0
    covered = F(0)
    for name,triangle in frontier:
        if not acknowledge(name):
            raise RuntimeError(f"No material acknowledgement for patch {name!r}")
        count += 1
        covered += twice_area(triangle)
        stamp.update((name+'\n').encode())
        for digit,child in enumerate(children(triangle)):
            next_frontier.append((name+str(digit),child))
    if covered != 1 or len({t for _,t in next_frontier}) != len(next_frontier):
        raise ValueError('Bad screen partition')
    return count,next_frontier,stamp.hexdigest()
