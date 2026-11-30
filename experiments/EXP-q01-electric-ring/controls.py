"""Additional checks after the primary calculation: original F, probe origin and fixed occupations."""
from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import combinations
import json
from pathlib import Path
import runpy

import numpy as np

from model import COUPLINGS, WORDS, casimir, irreps, motifs


def native():
    path=Path(__file__).resolve().parents[1]/'EXP-r130-crosscheck'/'r130_reference.py'
    raw=path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951'
    ref=runpy.run_path(str(path))
    rows=[]
    for word in WORDS:
        state=ref['named'](tuple(map(int,word)))
        states=[]
        for n in range(3):
            w=ref['word'](state)
            counts=[sum(bool(label&mask) for label in w) for mask in (1,2,4,8)]
            n4=sum(all(w[(i+j)%len(w)]&1 for j in range(4)) for i in range(len(w)))
            states.append(dict(n=n,L=len(w),port_counts=counts,N4=n4,H_X=len(w)+n4+sum(counts[2:])))
            if n<2:
                nxt=ref['forward'](state,(1,-1))
                assert ref['equal'](ref['backward'](nxt,(1,-1)),state)
                state=nxt
        rows.append(states)
    return rows


def shift_test():
    length,d=24,4
    samples=[]
    for w in WORDS:
        a=np.array([int(c)&1 for c in w]); m=motifs(a)
        samples.append([int(np.roll(m,-i)[:d].sum()) for i in range(length)])
    # Both arcs under test have four links. For |lambda|<=1/2 they cost at most 6k,
    # the complementary arcs cost at least 10k and never win.
    differences=[x-y for x,y in zip(*samples)]
    return dict(histogram_delta_active_edges=dict(sorted(Counter(differences).items())),
                mean_delta_V_over_h_at_plus_half=str(F(sum(differences),6*length)),
                per_start_delta_active_edges=differences)


def fixed_a_response():
    length=8
    words=np.zeros((70,length),dtype=int)
    for row,occupied in enumerate(combinations(range(length),4)):
        words[row,list(occupied)]=1
    m=motifs(words)
    n4=m.sum(axis=1)[:,None]
    c=np.array([casimir(r) for r in irreps(12)])[None,:]
    result={}
    for lam in COUPLINGS:
        w=np.exp(-n4-0.25*(length+lam*n4)*c)
        w/=w.sum()
        result[str(lam)]=float((w*c).sum()*(w*m[:,[0]]).sum()-(w*c*m[:,[0]]).sum())
    return result


def additional_controls():
    rows=native()
    shifted=shift_test()
    fixed=fixed_a_response()
    assert [r['L'] for r in rows[0]]==[24,19,23]
    assert [r['L'] for r in rows[1]]==[24,19,24]
    assert shifted['mean_delta_V_over_h_at_plus_half']=='1/36'
    assert fixed['-0.5']<0<fixed['0.5'] and abs(fixed['0.0'])<1e-12
    # First flip of the A preparation, incoming colour vacuum. Test sharp energy conservation.
    initial, final=rows[0][:2]
    released=initial['H_X']-final['H_X']
    gaps={str(lam): str((final['L']+F(str(lam))*final['N4'])*F(1,4)*F(4,3)) for lam in COUPLINGS}
    assert released==2 and all(F(gap)>released for gap in gaps.values())
    # With strictly positive electric weights lambda > -1 the final coefficient exceeds L-N4.
    threshold=F(released,1)/(F(4,3)*(final['L']-final['N4']))
    assert threshold==F(1,8)
    return dict(native=rows,shift=shifted,fixed_charge_response=fixed,
                          first_native_step=dict(released_h= released, minimum_nonzero_flux_energy_h=gaps,
                                                 uniform_exclusion_for_kappa_over_h_at_least=str(threshold)))


if __name__ == '__main__':
    print(json.dumps(additional_controls(), indent=2))
