"""Diagnostic only: temporary quartile occupancy after a fixed half-record burn."""
import argparse, json
from pathlib import Path
import numpy as np
from driver import RUN, SEEDS
from diagnostics import read_equal

def classify(root,limit):
    rows=read_equal(root,limit)
    n=len(rows[0])
    if n<16: return {"status":"SHORT"}
    histories=[np.array([r['plaquette'] for r in chain[n//2:]]) for chain in rows]
    lo,hi=np.quantile(np.concatenate(histories),[.25,.75],method="linear")
    table={}
    for seed,history in zip(SEEDS,histories):
        sectors=np.where(history<=lo,-1,np.where(history>=hi,1,0))
        extremes=sectors[sectors!=0]
        table[seed]=dict(low=int(sum(sectors<0)),middle=int(sum(sectors==0)),high=int(sum(sectors>0)),
                  sampled_changes_between_extremes=int(np.sum(extremes[1:]!=extremes[:-1])))
    return dict(status="DIAGNOSTIC_ONLY",cycles_per_chain=8*n,discarded_cycles=8*(n//2),
                lower=float(lo),upper=float(hi),per_seed=table,
                definition="Transitions counted on saved times after removing the middle. Empirical quartile crossings are not identified with physical phase transitions.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cycles",type=int,required=True)
    a=p.parse_args();print(json.dumps(classify(RUN,a.cycles),indent=2))
