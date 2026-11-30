"""Free-line Fresnel tails by compact two-dimensional polynomial quadrature."""
from math import factorial
import numpy as np

SCALE=10**8
CDF_PAD=5e-7
PI=float.fromhex("0x1.921fb54442d18p+1")


def sinc_poly(x):
    z=x*x
    p=1/factorial(19)
    # sin(x)/x through degree 18, with the correct alternating signs.
    p=-p
    for k in range(8,-1,-1):
        p=p*z+(-1)**k/factorial(2*k+1)
    return p


def sincos(x):
    """IEEE basic operations only; range |x|<1024 in this experiment."""
    turns=np.rint(x/(.5*PI)).astype(np.int64)
    y=x-turns*(.5*PI)
    z=y*y
    s=y*sinc_poly(y)
    c=-1/factorial(18)
    for k in range(8,-1,-1):
        c=c*z+(-1)**k/factorial(2*k)
    kind=turns%4
    return (np.select([kind==0,kind==1,kind==2],[s,c,-s],default=-c),
            np.select([kind==0,kind==1,kind==2],[c,-s,-c],default=s))


def sinc(x):
    small=abs(x)<=1
    out=np.empty_like(x)
    out[small]=sinc_poly(x[small])
    out[~small]=sincos(x[~small])[0]/x[~small]
    return out


def fejer(n):
    theta=(2*np.arange(n)+1)*PI/(2*n)
    nodes=sincos(theta)[1]
    k=np.arange(1,n//2+1)
    harmonics=sincos(2*k[:,None]*theta)[1]
    weights=2/n*(1-np.sum(2*harmonics/(4*k[:,None]**2-1),axis=0))
    assert np.min(weights)>0
    return nodes,weights


def tails(times,n=256):
    x,weights=fejer(n)
    w=.125
    u=w*(1+x[:,None])
    d=w-u/2
    v=d*x[None,:]
    c1=sincos(PI/(2*w)*(v+u/2))[1]
    c2=sincos(PI/(2*w)*(v-u/2))[1]
    factor=(64/(35*PI))*weights[:,None]*weights[None,:]*d*(c1*c2)**4
    values=np.empty((len(times),2))
    for j,t in enumerate(times):
        for k,a in enumerate((0.,.25)):
            freq=32+32*(v-a-1)/t
            values[j,k]=.5+np.sum(factor*freq*sinc(u*freq))
    lower=np.maximum(0,np.floor((values-CDF_PAD)*SCALE).astype(np.int64)-1)
    upper=np.minimum(SCALE,np.ceil((values+CDF_PAD)*SCALE).astype(np.int64)+1)
    return values,lower,upper
