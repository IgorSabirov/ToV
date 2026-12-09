"""Post-transfer control: charge the native b2 sites of a two-seam preparation."""
from itertools import permutations
import json
from structure import observation, readout

State = readout.spatial['State']
prepare = readout.spatial['prepare']
step = readout.spatial['step']
setup = readout.spatial['setup']


def trajectory(word, spins, labels, offset, stop):
    initial = prepare(word, [(3,j) for j in spins])
    atoms = [('atom', n) for n in labels]
    ring = tuple(zip(atoms, word, strict=True))
    state = State(ring[offset:] + ring[:offset], {atoms[n[1]]:v for n,v in initial.carriers.items()})
    readers = [(atoms[2],1), (atoms[4],1)]
    tags = [(atoms[5],2), (atoms[3],2)]
    previous = [False,False]
    for h in range(stop+1):
        state, successors = step(state, 'Q' if h%2 else 'I', readout.TABLES['A'])
        readers = [successors[p] for p in readers]
        tags = [successors[p] for p in tags]
        for idx, (reader, _) in enumerate(readers):
            i = next(i for i,(n,w) in enumerate(state.ring) if n == reader)
            cells = tuple((n,w,state.carriers.get(n)) for n,w in state.ring[i:]+state.ring[:i])
            if h % 2 and cells[0][1] & 2:
                previous[idx] = not previous[idx]
            truth = tags[idx][0] == reader
            assert truth == bool(previous[idx] and cells[0][1] & 2)
            yield (h, idx), cells, atoms[(5,3)[idx]], tags[idx][0], truth


def snap(case, labels=tuple(range(6)), offset=0):
    word, spins, h, idx = case
    row = next(r for r in trajectory(word, spins, labels, offset, h) if r[0]==(h,idx))
    _, cells, target, owner, truth = row
    return dict(initial_word=word, initial_j=spins, labels=labels, h=h, reader_index=idx,
                original_reader=('atom',labels[(2,4)[idx]]), target=target, actual_owner=owner,
                truth=truth, ring=cells, key=observation(cells,target))


def rename(term, perm):
    if term[0]=='atom':
        return ('atom',perm[term[1]])
    return (term[0],*(rename(child,perm) for child in term[1:]))


def main():
    labels = tuple(range(6))
    bare = setup(2,(0,0))[0]
    seen = {}
    best = None
    for decoration in range(1,64):
        word = tuple(w | (8 if decoration & (1<<i) else 0) for i,w in enumerate(bare))
        for spins in ((0,0),(-2,0),(0,-2),(-1,1),(1,-1)):
            for (h,idx),cells,target,owner,truth in trajectory(word,spins,labels,0,24):
                key = observation(cells,target)
                if key is None or key[-2:] != (None, True):
                    continue
                # Fix phase, the whole named ring, the local register and the entire +2 word.
                full = readout.signature(tuple(c[0] for c in cells),target)
                sample = (word,spins,h,idx)
                left_right = seen.setdefault((full,cells[0][1:],cells[2%len(cells)][1:],h%2), {})
                for other in left_right.get(not truth, {}).values():
                    if other[0] == word:
                        continue
                    rank = (max(h,other[2]), h+other[2], other, sample)
                    if best is None or rank < best[0]:
                        best = (rank,(other,sample) if truth else (sample,other))
                by_word = left_right.setdefault(truth, {})
                if word not in by_word or h < by_word[word][2]:
                    by_word[word] = sample
    if best is None:
        return dict(words=63, half_steps=[0,24], whole_name_ring_witness=None)
    a,b = best[1]
    x,y = snap(a),snap(b)
    wanted = tuple(c[0] for c in x['ring'])
    perm = next(p for p in permutations(labels) if rename(y['target'],p)==x['target']
                and tuple(rename(c[0],p) for c in y['ring'])==wanted)
    for origin in range(6):
        x,y = snap(a, labels, origin),snap(b, perm, origin)
        assert tuple(c[0] for c in x['ring'])==tuple(c[0] for c in y['ring'])
        assert x['ring'][0]==y['ring'][0] and x['ring'][2]==y['ring'][2]
        assert x['target']==y['target'] and x['truth']!=y['truth']
        assert x['key']==y['key'] and x['key'][-2:]==(None,True)
    return dict(words=63, half_steps=[0,24], cyclic_origin_checks=6, whole_name_ring_witness=[x,y])


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
