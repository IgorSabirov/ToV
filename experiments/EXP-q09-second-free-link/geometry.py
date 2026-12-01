"""Exact area readings and continuous orientation checks during a free drift."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'EXP-q09-sheet-feedback'))
from dynamics import virtual_kick
from mesh import CELLS, PATCH, corners, lifted, read_rim, vertex
from meter import cell_area

READ_DRIFT = F(1,8)


def drift(q, p, h):
    return {s: (q[s][0]+h*p[s][0], q[s][1]+h*p[s][1]) for s in CELLS}


def area(q, rotated):
    total = sum(cell_area(q, site, rotated) for site in PATCH)
    if total != read_rim(q) or sum(cell_area(q, s, rotated) for s in CELLS)!=9:
        raise ArithmeticError('Inconsistent contour, triangulation or full torus area')
    return total


def cross(u,v):
    return (u[0]*v[1]-u[1]*v[0])/2


def edge(a,b):
    return b[0]-a[0], b[1]-a[1]


def area_polynomials(q,p):
    for cell in CELLS:
        sites = corners(*cell)
        pos = lifted(q,sites)
        vel = [p[vertex(s)] for s in sites]
        for i in range(4):
            j,k = (i+1)%4, (i+2)%4
            u,v = edge(pos[i],pos[j]), edge(pos[i],pos[k])
            du,dv = edge(vel[i],vel[j]), edge(vel[i],vel[k])
            yield cell,i,(cross(u,v),cross(u,dv)+cross(du,v),cross(du,dv))


def minimum(poly,h):
    a,b,c = poly
    least = min(a, a+h*(b+c*h))
    if c>0 and 0 < -b < 2*c*h:
        least = min(least, a-b*b/(4*c))
    return least


def first_loss(poly):
    if minimum(poly,F(1))>0:
        return None
    low,high = F(0),F(1)
    for _ in range(54):
        mid = (low+high)/2
        if minimum(poly,mid)>0:
            low = mid
        else:
            high = mid
    return low,high


def geometry_journal(q1,p1,representatives,g,rotated):
    # Mechanics depends on the two marked loads. Proposal probabilities use the full field.
    first, second = {},{}
    for occ1,links1 in representatives.items():
        q2,p2 = virtual_kick(q1,p1,links1,g)
        if min(minimum(poly,F(1)) for _,_,poly in area_polynomials(q1,p2))<=0:
            raise ArithmeticError('Lost orientation on the way to the parent snapshot')
        first[occ1] = (area(q2,rotated), tuple(cell_area(q2,s,rotated) for s in PATCH))
        for occ2,links2 in representatives.items():
            _,p3 = virtual_kick(q2,p2,links2,g)
            if any(sum(v[i] for v in p3.values())!=0 for i in (0,1)):
                raise ArithmeticError('Momentum changed')
            polys = list(area_polynomials(q2,p3))
            lower = min(minimum(poly,READ_DRIFT) for _,_,poly in polys)
            if lower<=0:
                raise ArithmeticError('A triangle loses orientation before the common readout')
            measured = area(drift(q2,p3,READ_DRIFT),rotated)
            witnesses = []
            for cell,i,poly in polys:
                bounds = first_loss(poly)
                if bounds:
                    witnesses.append((bounds[0],bounds[1],cell,i,poly))
            witness = min(witnesses) if witnesses else None
            second[occ1,occ2] = (measured, lower, witness)
    return first,second
