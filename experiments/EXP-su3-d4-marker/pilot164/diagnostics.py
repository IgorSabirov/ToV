"""Summarize a fixed equal prefix of calibration chains, without inspecting held-out data."""
import argparse
import json
import math
import statistics as scalar_stats
from pathlib import Path
import numpy as np
from driver import ROOT, RUN, SEEDS, atomic_json, row_path
from r135 import statistics as stats

def read_equal(root,limit=None):
    chains=[]
    for seed in SEEDS:
        folder=root/str(seed)
        records=[]
        for path in sorted(folder.glob('sample-*.json')):
            record=json.loads(path.read_text())
            if record['role']!='calibration' or record['seed']!=seed or record['cycle']!=(len(records)+1)*8:
                raise ValueError(f'Invalid calibration history {path}')
            if limit and record["cycle"]>limit:
                break
            records.append(record)
        chains.append(records)
    n=min(map(len,chains))
    return [c[:n] for c in chains]

def summary(root,limit=None):
    chains=read_equal(root,limit)
    n=len(chains[0])
    if n<1:
        return {"complete_saved_per_chain":0}
    pooled=[r for rows in chains for r in rows]
    stats.validate_rows(pooled)
    m=dict(complete_saved_per_chain=n,complete_cycles_per_chain=8*n,
           median_seconds_per_eight=scalar_stats.median(x["seconds"] for x in pooled),
           total_saved_fields=n*4,geometry=pooled[0]['geometry'],beta=pooled[0]['beta'],
           fields_sha256_per_chain={s:rows[-1]['source_sha256'] for s,rows in zip(SEEDS,chains)})
    if n<16:
        m['status']='WARMUP'
        return m
    # Deterministic interim diagnostic. The first half is discarded provisionally.
    # Independent second-half hot/cold check in freeze_calibration uses the last quarter of the total.
    discard=n//2
    post=[{**row,"burn_sweeps":discard*8} for rows in chains for row in rows[discard:]]
    a=stats.freeze_calibration(post)
    ends={}
    for seed,rows in zip(SEEDS,chains):
        total=stats._streams(rows[discard:])
        ends[seed]={k:float(np.mean(val)) for k,val in total.items()}
    m.update(discarded_cycles=discard*8,retained_samples_per_chain=n-discard,
             diagnostic_burn_rule="discard first half of the equal prefix; compare starts in second half of retained samples",
             pilot_means=ends,mixing=a['mixing'],max_candidate_tau_saved=a['tau_max'],
             burn_checks=a['burn_checks'],start_agreement=a['start_agreement'],
             all_stability_checks=bool(a['stable']),unstable_streams=[
             [name,obs] for name, group in a['mixing'].items() for obs,s in group.items() if not s['stable']])
    m['status']='PILOT_DIAGNOSTICS_ONLY'
    if n>=256 and a['stable']:
        m['status']='INITIAL_PILOT_DIAGNOSTICS_PASSED'
        m['minimum_heldout_saves_per_chain']=a['heldout_min_saves']
        m['minimum_block_length']=a['block_length']
    if n>=256 and not a['stable']:
        m['status']='INITIAL_PILOT_MIXING_UNRESOLVED'
    return m

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=RUN)
    p.add_argument('--cycles',type=int,default=None)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    result=summary(a.root,a.cycles)
    if a.out:
        atomic_json(a.out,result)
    else:
        print(json.dumps(result,indent=2))
