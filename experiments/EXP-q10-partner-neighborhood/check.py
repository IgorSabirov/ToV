"""Exact return of a marked orbit and transfer of its fixed spatial lookup."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import runpy
import sys

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(EXP/'EXP-q10-local-arrival'))
from arrival import State, TABLES, prepare
from reader import answer, load_lookup, signature

prior = runpy.run_path(str(EXP/'EXP-q10-partner-memory/check.py'))
step, setup, read_partner = (prior[k] for k in ('step','setup','read_partner'))


def run_states(d,masks,j,table,limit,labels=tuple(range(6)),offset=0):
    word,left,right = setup(d,masks)
    initial = prepare(word,[(3,jj) for jj in j])
    atoms = [('atom',v) for v in labels]
    ring = tuple(zip(atoms,word,strict=True))
    state = State(ring[offset:]+ring[:offset],{atoms[n[1]]:v for n,v in initial.carriers.items()})
    readers = [(atoms[k],1) for k in (left,right)]
    targets = [(atoms[k+1],2) for k in (right,left)]
    initial_targets = [t[0] for t in targets]
    bits = [False,False]
    for h in range(limit+1):
        phase = 'Q' if h%2 else 'I'
        state,owners = step(state,phase,TABLES[table])
        readers = [owners[p] for p in readers]
        targets = [owners[p] for p in targets]
        for k,(r,_) in enumerate(readers):
            i = next(i for i,(n,w) in enumerate(state.ring) if n==r)
            cells = tuple((n,w,state.carriers.get(n)) for n,w in state.ring[i:]+state.ring[:i])
            truth = r==targets[k][0]
            bits[k],gate = read_partner(bits[k],phase,cells[0][1])
            assert truth == gate
            yield h,k,cells,initial_targets[k],targets[k][0],truth


def window(cells,radius):
    return tuple(cells[i%len(cells)][0] for i in range(-radius,radius+1))


def orbit(table='A',labels=tuple(range(6)),offset=0):
    seen,rows = {},[]
    for h,k,cells,target,owner,truth in run_states(3,(1,1),(0,0),table,600,labels,offset):
        if k != 1:
            continue
        # Root fixes the reader. The separate owner is used only to certify return.
        state_key = (h%2,cells,owner)
        if state_key in seen:
            return rows, (seen[state_key],h)
        seen[state_key] = h
        rows.append((cells,target,truth))
    raise ValueError('No return of the marked ring within 600 stages')


def fit(rows):
    decisions,examples = {},{}
    for h,(cells,target,truth) in enumerate(rows):
        if cells[0][1]&2:
            key = signature(window(cells,2),target)
            if key in decisions and decisions[key]!=truth:
                raise ValueError('Opposite decisions for the same occupied five-name query')
            decisions[key] = truth
            examples.setdefault(key,h)
    return decisions,examples


def orbit_limits(rows):
    groups = defaultdict(dict)
    for h,(cells,target,truth) in enumerate(rows):
        occupied = bool(cells[0][1]&2)
        all_names = tuple(c[0] for c in cells)
        data = {'whole_material':(h%2,tuple(c[1:] for c in cells)),
                'whole_names':signature(all_names,target)}
        if occupied:
            for radius in (0,1,2):
                data[f'occupied_r{radius}'] = signature(window(cells,radius),target)
        for name,key in data.items():
            g = groups[name]
            g[key] = g.get(key,0) | (2 if truth else 1)
    summary = {m:dict(keys=len(g),ambiguous=sum(v==3 for v in g.values())) for m,g in groups.items()}
    # The two whole-ring name lists are literally equal without renaming.
    a,b = (rows[i] for i in (7,155))
    assert a[2]!=b[2] and tuple(c[0] for c in a[0])==tuple(c[0] for c in b[0])
    assert [x[0][0][1] for x in (a,b)] == [1,3]
    a,b = (rows[i] for i in (0,32))
    assert a[2]!=b[2] and tuple(c[1:] for c in a[0])==tuple(c[1:] for c in b[0])
    a,b = (rows[i] for i in (123,411))
    assert a[2]!=b[2] and a[0][0][1:]==b[0][0][1:]==(3,(4,1))
    assert signature(window(a[0],1),a[1])==signature(window(b[0],1),b[1])
    assert signature(window(a[0],2),a[1])!=signature(window(b[0],2),b[1])
    return summary


def verify_relabel(rows, profile, lookup):
    tested = 0
    for table,labels,offset in product(TABLES, (tuple(range(6)),(54,11,83,32,7,28)),
                                        range(6) if profile=='deep' else (0,)):
        other,ret = orbit(table,labels,offset)
        assert ret == (0,576)
        for (orig,t0,y0),(cells,target,y) in zip(rows,other,strict=True):
            assert y==y0 and signature(window(orig,2),t0)==signature(window(cells,2),target)
            assert answer(window(cells,2),target,bool(cells[0][1]&2),lookup) is y
        tested += 1
    # Reuse the previous strongest pair, actually swapping 0 and 3 at preparation.
    swapped,_ = orbit('A',(3,1,2,0,4,5))
    a,b = rows[3][0],swapped[291][0]
    assert rows[3][2] and not swapped[291][2]
    assert a[0]==b[0] and a[1][0]!=b[1][0] and a[-1][0]!=b[-1][0]
    assert tuple(c[1:] for c in a)==tuple(c[1:] for c in b)
    return tested


def transfer(profile,lookup,training_h):
    # Never update lookup during transfer. Count empty ports separately.
    outcomes = defaultdict(Counter)
    fields = ('distance','masks','momenta','table','reader_index','h')
    examples = {}
    by_key = {}
    end = 24 if profile=='deep' else 12
    spins = range(-2,3) if profile=='deep' else (-1,0,1)
    for d,a,b,j,k,t in product((2,3),(1,3,5,7),(1,3,5,7),spins,spins,TABLES):
        group = 'same_preparation' if (d,a,b,j,k)==(3,1,1,0,0) else f'other_d{d}'
        for h,idx,cells,target,_,truth in run_states(d,(a,b),(j,k),t,end):
            occupied = bool(cells[0][1]&2)
            names = window(cells,2)
            guess = answer(names,target,occupied,lookup)
            if not occupied:
                assert not guess and not truth
                outcomes[group]['empty_correct'] += 1
                continue
            key = signature(names,target)
            by_key[key] = by_key.get(key,0) | (2 if truth else 1)
            decision = 'unknown' if guess is None else ('occupied_correct' if guess==truth else 'wrong')
            outcomes[group][decision] += 1
            if group!='same_preparation' and decision not in examples:
                examples[decision] = dict(run=dict(zip(fields,(d,[a,b],[j,k],t,idx,h),strict=True)),
                    names=names,target=target,normalized_query=key,truth=truth,answer=guess,
                    corresponding_orbit_h=training_h.get(key))
    return dict(outcomes=outcomes,occupied_keys=len(by_key),
                ambiguous_occupied_keys=sum(v==3 for v in by_key.values()),examples=examples)


def main(profile):
    rows,ret = orbit()
    assert ret==(0,576)
    lookup,examples = fit(rows)
    assert lookup == load_lookup()
    report = orbit_limits(rows)
    assert report['occupied_r1']['ambiguous']>0 and report['occupied_r2']['ambiguous']==0
    tested = verify_relabel(rows,profile,lookup)
    external = transfer(profile,lookup,examples)
    assert sum(sum(v.values()) for v in external['outcomes'].values()) == (80000 if profile=='deep' else 14976)
    def snapshot(h):
        cells,target,truth = rows[h]
        return dict(h=h,roots=cells,target=target,truth=truth)
    print(json.dumps(dict(assertions=dict(full_marked_return=True,whole_ring_controls=True,
        minimal_symmetric_radius_on_this_orbit=True,exact_lookup=True,representation_invariance=True,
        transfer_scored_without_refit=True),profile=profile,marked_repeat=ret,orbit_sampled=len(rows),
        representation_runs=tested,occupied=sum(bool(cells[0][1]&2) for cells,_,_ in rows),
        positive=sum(truth for _,_,truth in rows),orbit_classes=report,
        witnesses=[snapshot(h) for h in (0,3,7,32,123,155,291,411)],transfer=external,
        physical_readouts=None),indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['fast','deep'])
    main(parser.parse_args().profile)
