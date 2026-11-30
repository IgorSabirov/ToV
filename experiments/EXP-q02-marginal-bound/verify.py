"""Recheck a published integer certificate directly, without a transport optimizer."""
import argparse
import json
from pathlib import Path
import numpy as np
from certificate import boxes, checked_objective
from marginals import SCALE, tails
from operators import corners


def verify(cert):
    rate=cert["rate"]
    assert rate in (256,384) and cert["scale"]==SCALE
    times=np.arange(rate//4,2*rate+1)/rate
    _,lo,hi=tails(times)
    # An enclosing interval may be wider than this machine's recomputation.
    saved_lo=np.array(cert["marginal_lower"])
    saved_hi=np.array(cert["marginal_upper"])
    # Each computation already encloses the exact CDF. Verify the published
    # objective with the recomputed enclosure as well as its recorded enclosure.
    allowed,cost=boxes(corners(rate),rate)
    for key in ("entrance_only","both_marginals"):
        d=cert[key]
        alpha,beta=np.array(d["alpha"]),np.array(d["beta"])
        assert alpha.dtype.kind=="i" and beta.dtype.kind=="i" and max(abs(alpha).max(),abs(beta).max())<10*SCALE
        assert alpha.shape==beta.shape==(len(cost),) and (key!="entrance_only" or np.all(beta==0))
        num=checked_objective(allowed,cost,alpha,beta,lo,hi)
        saved=checked_objective(allowed,cost,alpha,beta,saved_lo,saved_hi)
        assert d["upper_numerator"]==saved and d["upper_denominator"]==SCALE**2
        assert num<=d["upper_numerator"]
        print(key,num,"/",SCALE**2,"=",num/SCALE**2)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("certificate",type=Path)
    verify(json.loads(p.parse_args().certificate.read_text()))
