"""Replay the local contact on independently located QI snapshots; use no external journals."""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT/'two-cells'),str(ROOT/'six-cell'),str(ROOT.parent/'EXP-r130-crosscheck')]
import r130_reference as R
from contact import collision
from survey import trace


def audit():
    late=Counter()
    arrivals=Counter()
    for gap in (2,3,4):
        for flags in product((0,1),repeat=6):
            for omit in (None,*range(6)):
                if omit is not None and flags[omit]:
                    continue
                times={}
                rank=0
                for t,ring,idx,ports,tags in trace(gap,flags,omit,85,a2_sites=(72,)):
                    station=ports['station']
                    if station in tags:
                        rank+=1
                        i=idx[station]
                        assert tuple(ring[(i+k)%len(ring)][1] for k in (-1,0,1))==(2,9,0)
                        arrivals[rank==6]+=1
                    probe,=[node for node,w in ring if w&4 and node!=ports['core']]
                    mark=ports['mark']
                    k=idx[mark]
                    if probe==ports['writer']:
                        event='writer'
                        assert ring[idx[probe]][1]==6
                    elif ring[k][1]==8 and ring[(k+1)%len(ring)]==(probe,4):
                        event='receiver'
                        assert dict(R.interact(ring,(1,-1)))[R.join(mark,probe)]==12
                    else:
                        continue
                    words=tuple(w for node,w in ring)
                    assert collision(words)==words and not any((w&3)==3 for w in words)
                    assert event not in times
                    times[event]=t
                    late[event]+=1
                assert times['receiver']-times['writer']==rank==6-(omit is not None)
    assert late=={'writer':768,'receiver':768}
    assert arrivals=={False:3840,True:192}
    return dict(late_unchanged=late,early_hits=dict(arrivals))


def first_loss(gap):
    words=[0]*96
    words[4],words[5]=3,9
    if gap is not None:
        words[5+gap]=1
    for t in range(600):
        out=collision(words)
        words=[(v&10)|(out[(i+1)%96]&5) for i,v in enumerate(out)]
        if t and (words[5]&10)!=2:
            return t+1
    raise AssertionError('Expected loss in tested window')


if __name__=='__main__':
    table=Counter()
    for l,r in product(range(16),repeat=2):
        no,hit=[collision((0,l,w,r,0))[2] for w in (2,6)]
        table[no,hit]+=1
    assert table=={(2,6):160,(1,2):48,(6,9):48}
    assert first_loss(None)==574
    assert all(first_loss(g)==g+2 for g in range(2,33))
    print(json.dumps(dict(**audit(),isolated_first_loss=574),indent=2))
