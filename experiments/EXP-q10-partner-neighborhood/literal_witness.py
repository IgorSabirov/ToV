"""Replay the post-transfer collision of the complete ordered list of names."""
import json

from check import orbit, run_states


def compare(labels,offset):
    rows,period = orbit('A',labels,offset)
    original,target,yes = rows[288]
    h,_,other,target2,owner,no = next(
        r for r in run_states(3,(1,3),(0,-1),'A',7,labels,offset) if r[:2]==(7,1))
    assert period==(0,576) and target==target2 and yes and not no
    assert tuple(c[0] for c in original)==tuple(c[0] for c in other)
    assert original[0][1:]==(3,(4,1)) and other[0][1:]==(7,(4,-2))
    return dict(target=target,baseline=dict(h=288,cells=original,truth=yes),
                transfer=dict(h=h,cells=other,truth=no,target_owner=owner))


if __name__ == '__main__':
    representative = compare(tuple(range(6)),0)
    for labels in (tuple(range(6)),(54,11,83,32,7,28)):
        for offset in range(6):
            compare(labels,offset)
    print(json.dumps(dict(orbit_and_preparation='table A',representation_checks=12,
                          witness=representative),indent=2))
