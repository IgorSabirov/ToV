"""Test two origin labels on disjoint impulse grids and on explicit colored b2 words."""
import argparse
from collections import Counter, defaultdict
from itertools import permutations, product
import json
from origin import PRIOR, Reader, fit_origin, names_key, observations, readout, snap, trajectory

OLD = ((0,0),(-2,0),(0,-2),(-1,1),(1,-1))
FRESH = ((-1,-1),(1,1),(2,2),(-2,-2))
LONG_MASKS = ((0,0),(1,1),(3,3),(1,3),(3,1),(5,5),(8,8),(9,9),(1,8),(8,1))
LABELS = tuple(range(6))


def word_for(decoration):
    return tuple(w | (8 if decoration & (1 << i) else 0)
                 for i,w in enumerate((1,1,1,2,1,2)))


def stream(d,a,b,j,k,table,end,labels=LABELS,offset=0):
    if a >= 0:
        yield from readout.run_states(d,(a,b),(j,k),table,end,labels,offset)
    else:
        assert d == 2 and table == 'A'
        for (h,idx),cells,t,owner,truth in trajectory(word_for(b),(j,k),labels,offset,end):
            yield h,idx,cells,t,owner,truth


def snapshot(ref,labels=LABELS,offset=0):
    h,d,a,b,j,k,table,idx = ref
    row = next(r for r in stream(d,a,b,j,k,table,h,labels,offset) if r[:2] == (h,idx))
    _,_,cells,t,owner,truth = row
    reader = ('atom',labels[(4-d,4)[idx]])
    return dict(ref=ref, labels=labels, reader=reader, target=t, ring=cells, owner=owner,
                truth=truth, key=observations(cells,t,reader)[1])


def previous_pair(model,control):
    archive = json.loads((PRIOR/'empty-witness.json').read_text())['whole_name_ring_witness']
    reports = []
    for stored in archive:
        labels = tuple(stored['labels'])
        case = tuple(stored[k] for k in ('initial_word','initial_j','h','reader_index'))
        row = snap(case,labels)
        old,new = observations(row['ring'],row['target'],row['original_reader'])
        assert row['truth']==stored['truth'] and list(old)==stored['key']
        reports.append(dict(h=row['h'], reader=row['original_reader'],target=row['target'],
                            truth=row['truth'], old=old, new=new, old_guess=control.predict(old)[0],
                            guess=model.predict(new)[0]))
    assert reports[0]['old']==reports[1]['old'] and reports[0]['truth']!=reports[1]['truth']
    return reports


def outcome(value, truth):
    if value is None:
        return 'unknown'
    if value == truth:
        return 'correct'
    return 'false_yes' if value else 'false_no'


class Classes:
    def __init__(self):
        self.old = {}
        self.new = {}
        self.parent = {}

    def record(self, old, new, truth):
        bit = 2 if truth else 1
        self.old[old] = self.old.get(old,0) | bit
        self.new[new] = self.new.get(new,0) | bit
        assert self.parent.setdefault(new,old) == old

    def summary(self):
        mixed = [new for new,mask in self.new.items() if mask==3]
        return dict(old_keys=len(self.old), old_mixed=sum(x==3 for x in self.old.values()),
                    new_keys=len(self.new), new_mixed=len(mixed),
                    old_classes_still_mixed=len({self.parent[key] for key in mixed}),
                    mixed_at_empty_second_b1_with_b2=sum(key[-2:]==(None,True) for key in mixed))


class Witnesses:
    def __init__(self):
        self.maps = {'window':{}, 'full_names_phase_two_cells':{}}
        self.best = {}

    def record(self, ref, cells, target, reader, key, truth):
        h,d,*_ = ref
        all_names = names_key(tuple(c[0] for c in cells),target,reader)
        complete = (all_names,h%2,cells[0][1:],cells[2%len(cells)][1:])
        for kind,index in self.maps.items():
            labels = index.setdefault(key if kind=='window' else complete, {})
            if truth not in labels or ref < labels[truth]:
                labels[truth] = ref
            if (not truth) not in labels:
                continue
            other = labels[not truth]
            category = (kind,tuple(sorted((d,other[1]))),key[-2:] == (None,True))
            rank = (ref[1:7]==other[1:7],max(h,other[0]),h+other[0],min(ref,other),max(ref,other))
            before = self.best.get(category)
            if before is None or rank < before[0]:
                self.best[category] = (rank, (ref,other) if not truth else (other,ref))

    def report(self):
        examples = []
        for category,(_,refs) in sorted(self.best.items()):
            x,y = (snapshot(r) for r in refs)
            def observed_names(row):
                if category[0]=='window':
                    return readout.window(row['ring'],2)
                return tuple(c[0] for c in row['ring'])
            from empty_port import rename
            perm = next(p for p in permutations(LABELS) if rename(y['reader'],p)==x['reader']
                        and rename(y['target'],p)==x['target']
                        and tuple(rename(n,p) for n in observed_names(y))==observed_names(x))
            for offset in range(6):
                x,y = snapshot(refs[0],LABELS,offset),snapshot(refs[1],perm,offset)
                assert x['reader']==y['reader'] and x['target']==y['target']
                assert observed_names(x)==observed_names(y) and x['key']==y['key']
                assert not x['truth'] and y['truth']
                if category[0]!='window':
                    assert x['ref'][0]%2==y['ref'][0]%2
                    assert all(x['ring'][i][1:]==y['ring'][i][1:] for i in (0,2))
            examples.append(dict(scope=category[0], distances=category[1], empty_second_with_b2=category[2],
                                 cyclic_replays=6, pair=[x,y]))
        return dict(index={k:dict(keys=len(v),mixed=sum(len(x)==2 for x in v.values()))
                           for k,v in self.maps.items()}, examples=examples)


def cases(profile):
    full = profile=='deep'
    masks = range(16) if full else (0,1,3,8)
    pairs = [(a,b) for a,b in product(masks,repeat=2) if not (a in (1,3,5,7) and b in (1,3,5,7))]
    tables = tuple(readout.TABLES) if full else ('A',)
    end = 128 if full else 24
    assert not (set(OLD) & set(FRESH))
    for group,spins in [('previous',OLD if full else OLD[:3]),('fresh',FRESH if full else FRESH[:2])]:
        for d,(a,b),(j,k),table in product((2,3),pairs,spins,tables):
            yield group,d,a,b,j,k,table,end
    spins = OLD+FRESH if full else OLD[:3]
    for d,(a,b),(j,k) in product((2,3),LONG_MASKS,spins):
        yield 'long',d,a,b,j,k,'A',575 if full else 48
    for bits,(j,k) in product(range(1,64),spins):
        yield 'colored',2,-1,bits,j,k,'A',128 if full else 24


def main(profile):
    training, baseline = fit_origin()
    model,control = Reader(training),Reader(baseline)
    previous = previous_pair(model,control)
    sets = defaultdict(Classes)
    scores = defaultdict(Counter)
    controls = defaultdict(Counter)
    evidence = Witnesses()
    rows,_ = readout.orbit()
    for h,(cells,t,truth) in enumerate(rows):
        old,new = observations(cells,t,('atom',4))
        assert model.predict(new)[0] is truth
        if new is not None:
            sets['union'].record(old,new,truth)
            evidence.record((h,3,1,1,0,0,'A',1),cells,t,('atom',4),new,truth)
    for group,d,a,b,j,k,table,end in cases(profile):
        bucket = f'{group}_d{d}'
        for h,idx,cells,t,owner,truth in stream(d,a,b,j,k,table,end):
            reader = ('atom',(4-d,4)[idx])
            old,new = observations(cells,t,reader)
            assert truth == (owner==cells[0][0])
            if new is None:
                assert model.predict(new)[0] is False and not truth
                scores[bucket]['empty_correct'] += 1
                continue
            decision = outcome(model.predict(new)[0],truth)
            scores[bucket][decision] += 1
            controls[bucket][outcome(control.predict(old)[0],truth)+'_to_'+decision] += 1
            for partition in ('union',group,bucket):
                sets[partition].record(old,new,truth)
            evidence.record((h,d,a,b,j,k,table,idx),cells,t,reader,new,truth)
    totals = {group:sum(sum(v.values()) for k,v in scores.items() if k.startswith(group+'_'))
              for group in ('previous','fresh','long','colored')}
    if profile=='deep':
        assert totals==dict(previous=1238400,fresh=990720,long=207360,colored=146286)
        assert sum(x==3 for x in sets['previous'].old.values())==69
    limits = evidence.report()
    assert limits['index']['window']['mixed']==sets['union'].summary()['new_mixed']
    return dict(profile=profile,assertions=dict(source_verified=True,prepared_pair_replayed=True,
                independent_owner_checked=True,grids_checked=True,witness_replay_checked=True),
                calibration_keys=len(training),prior_pair=previous,totals=totals,scores=scores,
                change_from_control=controls,classes={name:s.summary() for name,s in sets.items()},witnesses=limits)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['fast','deep'])
    print(json.dumps(main(parser.parse_args().profile),indent=2))
