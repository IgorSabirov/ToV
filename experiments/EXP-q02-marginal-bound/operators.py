"""Exact-integer products with nearest fixed-point rounding for the corner costs."""
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path
import numpy as np

Q = 1 << 60
D = 1 << 26
ROOT = Path(__file__).resolve().parents[2]


def rounded(x, denominator):
    return (x+denominator//2)//denominator


class Matrix:
    def __init__(self, re, im=None):
        self.re = np.array(re,dtype=object)
        self.im = np.zeros_like(self.re) if im is None else np.array(im,dtype=object)

    def __add__(self,other):
        return Matrix(self.re+other.re,self.im+other.im)

    def __neg__(self):
        return Matrix(-self.re,-self.im)

    def __matmul__(self,other):
        return Matrix(rounded(self.re@other.re-self.im@other.im,Q),
                      rounded(self.re@other.im+self.im@other.re,Q))

    def adj(self):
        return Matrix(self.re.T,-self.im.T)

    def scale(self,num,den):
        return Matrix(rounded(num*self.re,den),rounded(num*self.im,den))

    def slice(self,rows):
        return Matrix(self.re[rows],self.im[rows])

    def low_parts(self):
        return [rounded(a,Q//D).astype(np.int64) for a in (self.re,self.im)]


def zero(n,m):
    return Matrix(np.zeros((n,m),dtype=object))


def identity(n):
    return Matrix(Q*np.identity(n,dtype=int).astype(object))


def blocks(parts):
    return Matrix(np.block([[b.re for b in row] for row in parts]),
                  np.block([[b.im for b in row] for row in parts]))


def read_matrix(raw):
    def part(k):
        def entry(row):
            v=Fraction(row[k])
            return rounded(Q*v.numerator,v.denominator)
        return [[entry(pair) for pair in line] for line in raw]
    return Matrix(part(0),part(1))


def kinetic(links,count):
    k=zero(2*count,2*count)
    for i,link in enumerate(links):
        row=[zero(2,2) for _ in range(count)]
        row[i]=-identity(2)
        row[(i+1)%len(links)]=link
        edge=blocks([row])
        k=k+edge.adj()@edge
    return k


def setup():
    events=json.loads((ROOT/"closure/inputs/q02_paired_orientation.json").read_text())["realizations"]
    pair={r["case"]:r for r in events if r["frame"]=="original" and r["order"]=="MS"}
    ux,uy,uz=[read_matrix(r["link"]) for r in pair["A"]["rows"]]
    eye=identity(2)
    z=zero(2,2)
    s=isqrt(Q*Q//2)
    a=Matrix([[4,0],[0,4]],[[0,3],[3,0]]).scale(Q,5)
    split=blocks([[z,eye,z],[z,a.adj(),z],[uz,z,eye],[-uz,z,eye]]).scale(s,Q)
    contact=blocks([[eye,z,z,z],[z,eye,z,z],[z,z,eye.scale(s,Q),eye.scale(s,Q)],
                    [z,z,eye.scale(s,Q),-eye.scale(s,Q)]]).scale(7,10)
    old=split@kinetic([ux,uy,uz],3)@split.adj()
    new=kinetic([a,a.adj()@uy,uz@ux],4)
    common=blocks([[identity(8).scale(2,1),contact],[contact.adj(),identity(8).scale(1,2)]])
    def lift(k):
        return common+blocks([[k,zero(8,8)],[zero(8,8),zero(8,8)]])
    h0,h1=lift(old),lift(new)
    local=Matrix(Q*np.diag([0]*4+[1]*2+[-1]*2+[0]*8).astype(object)).scale(7,10)
    spin=ux@uy@uz@blocks([[read_matrix(pair[k]["spinor"]) for k in ("A","B")]])
    state=blocks([[split@blocks([[spin],[zero(4,2)]])],[zero(8,2)]])
    return (h0,h1+local,h1),state


def powers(h,rate):
    step=Matrix(h.im,-h.re).scale(1,rate)
    term=identity(16)
    prop=term
    for n in range(1,13):
        term=(term@step).scale(1,n)
        prop=prop+term
    series=[identity(16)]
    for _ in range(2*rate):
        series.append(series[-1]@prop)
    return series


def corners(rate):
    ops,state=setup()
    old,strip,new=[powers(h,rate) for h in ops]
    times=list(range(rate//4,2*rate+1))
    right=[];left=[]
    for j in times:
        right.append((strip[j].adj()@(old[j]@state)).low_parts())
        left.append((new[2*rate-j].slice(slice(10,12))@strip[j]).low_parts())
    lr,li=np.moveaxis(np.array(left),1,0)
    rr,ri=np.moveaxis(np.array(right),1,0)
    assert max(int(np.max(abs(x))) for x in (lr,li,rr,ri))<=2*D
    result=np.zeros((len(times),len(times)))
    for channel in range(2):
        for c,sign in ((0,-1),(1,1)):
            # Sums of 32 products of integers of magnitude <= 2D fit signed int64.
            real=rr[:,:,c]@lr[:,channel,:].T-ri[:,:,c]@li[:,channel,:].T
            imag=rr[:,:,c]@li[:,channel,:].T+ri[:,:,c]@lr[:,channel,:].T
            result+=.5*sign*((real.astype(float)/D**2)**2+(imag.astype(float)/D**2)**2)
    return result
