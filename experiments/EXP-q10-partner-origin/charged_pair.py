"""Supplementary, literal test at d=3, with fixed a1(4), b1(2) and empty b1(+2), b2(+2)=1."""
from itertools import product
import json
from origin import observations, readout

State = readout.spatial['State']
prepare = readout.spatial['prepare']
step = readout.spatial['step']


def states(word, spins, stop, offset=0):
    state = prepare(word, [(3,j) for j in spins])
    state = State(state.ring[offset:]+state.ring[:offset], state.carriers)
    reader, target = (('atom',4),1), (('atom',2),2)
    parity = False
    for h in range(stop+1):
        state, move = step(state,'Q' if h%2 else 'I',readout.TABLES['A'])
        reader, target = move[reader], move[target]
        pos = next(i for i,(n,_) in enumerate(state.ring) if n==reader[0])
        cells = tuple((n,w,state.carriers.get(n)) for n,w in state.ring[pos:]+state.ring[:pos])
        if h%2 and cells[0][1]&2:
            parity = not parity
        truth = reader[0]==target[0]
        assert truth == bool(parity and cells[0][1]&2)
        if cells[0][1]&2 and cells[2%len(cells)][1]&10 == 8:
            yield h,cells,target[0],truth


def full_observation(cells,h):
    return tuple(c[0] for c in cells), h%2, cells[0][1:], cells[2%len(cells)][1:]


def replay(ref,offset=0):
    h,word,spins = ref
    row = next(row for row in states(word,spins,h,offset) if row[0]==h)
    _,cells,owner,truth = row
    return dict(h=h,word=word,initial_j=spins,ring=cells,owner=owner,truth=truth,
                input=observations(cells,('atom',2),('atom',4))[1])


def main():
    originals = (readout.spatial['setup'](3,(0,0))[0],readout.spatial['setup'](3,(1,1))[0],
                 readout.spatial['setup'](3,(3,3))[0])
    words = sorted({tuple(w | (8 if bits & (1<<i) else 0) for i,w in enumerate(base))
                    for base,bits in product(originals,range(1,64))})
    momenta = ((0,0),(-2,0),(0,-2))
    seen = {'window':{}, 'full_names_phase_two_cells':{}}
    best = {}
    samples = 0
    for word,spins in product(words,momenta):
        for h,cells,owner,truth in states(word,spins,383):
            samples += 1
            ref = (h,word,spins)
            keys = (observations(cells,('atom',2),('atom',4))[1],full_observation(cells,h))
            for (scope,index),key in zip(seen.items(),keys,strict=True):
                reps = index.setdefault(key,{})
                if truth not in reps or ref < reps[truth]:
                    reps[truth] = ref
                if (not truth) in reps:
                    other = reps[not truth]
                    rank = (other[1]==word,max(h,other[0]),h+other[0],min(ref,other),max(ref,other))
                    if scope not in best or rank<best[scope][0]:
                        best[scope]=(rank,(other,ref) if truth else (ref,other))
    pairs = {}
    for scope,(_,refs) in best.items():
        for offset in range(6):
            a,b=(replay(ref,offset) for ref in refs)
            assert a['input']==b['input'] and a['input'][-2:]==(None,True)
            assert not a['truth'] and b['truth']
            assert readout.window(a['ring'],2)==readout.window(b['ring'],2)
            if scope=='full_names_phase_two_cells':
                assert full_observation(a['ring'],a['h'])==full_observation(b['ring'],b['h'])
        pairs[scope]=[a,b]
    return dict(d=3, reader='a1(4)', target='b1(2)', table='A', directed_preparations=len(words)*len(momenta),
                words=len(words), half_steps=[0,383], eligible_samples=samples,
                classes={k:dict(keys=len(v),mixed=sum(len(x)==2 for x in v.values())) for k,v in seen.items()},
                pairs=pairs)


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
