"""Reconstruct local cells using only attenuation counts and shared vertex IDs."""
from itertools import combinations
from math import isclose, log, sqrt
import numpy as np


def unit(packet):
    origin,received,total = packet
    if not (0 < received < origin <= total):
        raise ValueError('Unresolved calibration or invalid packet')
    return log(origin/received)


def squared(packet,scale):
    home,received,total = packet
    if not (0 <= received <= home <= total and home>0):
        raise ValueError('Invalid attenuation count')
    return log(home/received)/scale if received else None


def key(a,b):
    return ''.join(sorted((a,b)))


def cell(lengths,apex):
    ids = ['X','Y','Z',apex]
    base = ids[0]
    d = lambda a,b: 0. if a==b else lengths[key(a,b)]
    g = np.array([[(d(base,a)+d(base,b)-d(a,b))/2 for b in ids[1:]] for a in ids[1:]])
    eigen = np.linalg.eigvalsh(g)
    if eigen[0]<=1e-10:
        raise ValueError('Cell is not positive definite')
    # Work in the basis of the shared triangle. The height is normal to that plane.
    proj = np.linalg.solve(g[:2,:2],g[:2,2])
    height2 = g[2,2] - proj @ g[:2,:2] @ proj
    return float(sqrt(np.linalg.det(g))/6), sqrt(height2), proj, g[:2,:2]


def read(packet,scale):
    a,b = [{k:squared(v,scale) for k,v in packet[name].items()} for name in ('first','second')]
    cross = squared(packet['cross'],scale)
    if None in (*a.values(),*b.values(),cross):
        return dict(outcome='unreachable', volume=None)
    face = [key(u,v) for u,v in combinations('XYZ',2)]
    if any(not isclose(a[k],b[k],rel_tol=1e-11) for k in face):
        return dict(outcome='different_face', volume=None)
    va,ha,pa,metric = cell(a,'O')
    vb,hb,pb,_ = cell(b,'W')
    tangent2 = float((pa-pb) @ metric @ (pa-pb))
    same,opposite = tangent2+(ha-hb)**2,tangent2+(ha+hb)**2
    if not isclose(cross,opposite,abs_tol=1e-10) or isclose(cross,same,abs_tol=1e-10):
        return dict(outcome='opposition_unverified', volume=None, measured_cross2=cross)
    return dict(outcome='two_cells', volume=va+vb, cell_volumes=[va,vb], face_squared=[a[k] for k in face],
                squared_cross=cross, same_side_prediction=same, opposite_side_prediction=opposite)
