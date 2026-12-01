"""An area meter using only triangle edge lengths in the deformed mesh."""
from fractions import Fraction as F
from math import isqrt

from mesh import corners, lifted


def square_length(a, b):
    return (a[0]-b[0])**2 + (a[1]-b[1])**2


def triangle_area(a, b, c):
    u, v, w = square_length(a,b), square_length(b,c), square_length(c,a)
    squared = F(2*(u*v+v*w+w*u)-u*u-v*v-w*w, 16)
    top, bottom = isqrt(squared.numerator), isqrt(squared.denominator)
    if top*top != squared.numerator or bottom*bottom != squared.denominator or top == 0:
        raise ArithmeticError('Invalid triangle readout on a rational planar mesh')
    return F(top, bottom)


def cell_area(positions, site, rotated=False):
    points = lifted(positions, corners(*site))
    if rotated:
        points = points[1:] + points[:1]
    a,b,c,d = points
    return triangle_area(a,b,c) + triangle_area(a,c,d)
