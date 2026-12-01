"""Post-run localization of ambiguous observations, split by actual preparation distance."""
import json
from collections import defaultdict
from itertools import product

from check import OLD, SPINS
from structure import observation, readout


def main():
    groups = defaultdict(dict)
    for d, (a,b), js, table in product((2,3), product(range(16),repeat=2), SPINS, readout.TABLES):
        if a in OLD and b in OLD:
            continue
        for _,_,cells,target,_,truth in readout.run_states(d,(a,b),js,table,128):
            key = observation(cells,target)
            if key is not None:
                group = groups[(d,key[-2] is None,key[-1])]
                group[key] = group.get(key,0) | (2 if truth else 1)
    union = {}
    output = []
    for (d,empty,bit), states in sorted(groups.items()):
        for key,label in states.items():
            union[key] = union.get(key,0) | label
        output.append(dict(d=d,second_b1_empty=empty,b2=bit,keys=len(states),
                           ambiguous=sum(label==3 for label in states.values())))
    return dict(strata=output, union=dict(keys=len(union),ambiguous=sum(v==3 for v in union.values())))


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
