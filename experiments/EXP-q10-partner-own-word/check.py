"""Prospective whole-word predictions; separate exact-input collision census."""
import argparse
from collections import Counter, defaultdict
from itertools import product, permutations
import json

from word_reader import (Forecast, HERE, LABELS, NEW_SPINS, OLD_SPINS, LONG_MASKS,
                         blind_preparations, blind_rows, initial_word, observations, query, readout)
from empty_port import rename
from arrival import State, contact, owners_at_I, owners_at_Q, prepare, transport, TABLES


def cases(full):
    tables = ('A','B') if full else ('A',)
    masks = range(16) if full else (0,1,3,8,9)
    pairs = tuple(product(masks,repeat=2))
    for d,ms,js in product((2,3),LONG_MASKS,OLD_SPINS if full else OLD_SPINS[:3]):
        yield 'reference', (d,initial_word(d,ms),js,(3,3),'A'), 0,575 if full else 48
    for d,ms,js,table in product((2,3),pairs,NEW_SPINS if full else NEW_SPINS[:2],tables):
        if not all(m in (1,3,5,7) for m in ms):
            yield 'impulse', (d,initial_word(d,ms),js,(3,3),table), 0,256 if full else 24
    decorations = tuple(x for x in product(range(4), repeat=2) if any(bits&1 for bits in x))
    for d,ms,extra in product((2,3),pairs,decorations if full else ((1,0),(3,0))):
        yield 'spectator', (d,initial_word(d,ms,extra),(0,0),(3,3),'A'), 0,192 if full else 24
    for d,ms,energies,js,table in product((2,3),LONG_MASKS if full else LONG_MASKS[:2],
                                          ((2,4),(4,2)), ((0,0),(-1,1),(1,-1)),tables):
        yield 'energy', (d,initial_word(d,ms),js,energies,table), 0,575 if full else 48
    if full:
        for d,ms,js in product((2,3),LONG_MASKS,NEW_SPINS):
            yield 'late', (d,initial_word(d,ms),js,(3,3),'A'),257,1151


def outcome(guess,truth):
    if guess is None:
        return 'unknown'
    if guess==truth:
        return 'correct_yes' if truth else 'correct_no'
    return 'false_yes' if guess else 'false_no'


def evaluate_blind(model):
    rows = json.loads((HERE/'predictions.json').read_text())
    assert rows == json.loads(json.dumps(blind_rows(model)))
    actual = []
    for prep in blind_preparations():
        values = {(h,idx):(query(c,t,r),truth) for h,idx,c,t,r,_,truth
                  in observations(prep,96,marked=True)}
        for row in rows:
            if row['prep']!=json.loads(json.dumps(prep)):
                continue
            key, truth = values[row['h'],row['reader']]
            assert list(key)==row['key']
            actual.append(dict(h=row['h'],reader=row['reader'],truth=truth,
                               outcome=outcome(row['prediction'],truth)))
    assert len(actual)==len(rows)==64
    return dict(totals=Counter(row['outcome'] for row in actual), verification=actual)


def snapshot(ref,labels=LABELS,offset=0):
    h,prep,idx=ref
    _,_,cells,t,r,owner,truth=next(x for x in observations(prep,h,marked=True,labels=labels,offset=offset)
                                   if x[:2]==(h,idx))
    return dict(h=h,prep=prep,idx=idx,labels=labels,cells=cells,target=t,reader=r,
                owner=owner,truth=truth,key=query(cells,t,r))


def undo(row):
    """Pull the actually encountered b1 and the a1 reader back to their prepared atoms."""
    d,word,js,es,table = row['prep']
    cells = row['cells']
    current = State(tuple((n,w) for n,w,_ in cells),{n:v for n,_,v in cells if v is not None})
    ports = [(cells[0][0],1),(cells[0][0],2)]
    for h in range(row['h'],-1,-1):
        if h%2:
            previous = transport(current,inverse=True)
            moves = owners_at_Q(previous,current)
        else:
            previous = contact(current,shell_for_cost=TABLES[table])
            moves = owners_at_I(previous,current)
        inverse = {dest:src for src,dest in moves.items()}
        ports = [inverse[p] for p in ports]
        current = previous
    initial = prepare(word,list(zip(es,js,strict=True)))
    atoms = [('atom',i) for i in row['labels']]
    expected = State(tuple((atoms[n[1]],w) for n,w in initial.ring),
                     {atoms[n[1]]:v for n,v in initial.carriers.items()})
    assert current.same(expected) and ports[0]==(row['reader'],1)
    assert (ports[1][0] == row['target']) == row['truth']
    return ports[1][0]


class Witnesses:
    def __init__(self):
        self.seen = {}
        self.best = {}

    def record(self,key,ref,truth):
        pair = self.seen.setdefault(key,{})
        if truth not in pair or ref < pair[truth]:
            pair[truth]=ref
        if (not truth) not in pair:
            return
        other=pair[not truth]
        ds=tuple(sorted((ref[1][0],other[1][0])))
        charged=(key[2] is None and key[3])
        category=ds,charged
        rank=(ref[1]==other[1],ref[2]!=other[2],ref[0]%2!=other[0]%2,max(ref[0],other[0]),
              ref[0]+other[0],min(ref,other),max(ref,other))
        if category not in self.best or rank<self.best[category][0]:
            self.best[category]=(rank,(other,ref) if truth else (ref,other))

    def report(self):
        result=[]
        for (ds,charged),(_,refs) in sorted(self.best.items()):
            x,y=(snapshot(ref) for ref in refs)
            want=readout.window(x['cells'],2)
            perm=next(p for p in permutations(LABELS) if rename(y['reader'],p)==x['reader']
                      and rename(y['target'],p)==x['target']
                      and tuple(rename(n,p) for n in readout.window(y['cells'],2))==want)
            for offset in range(6):
                x,y=snapshot(refs[0],LABELS,offset),snapshot(refs[1],perm,offset)
                assert x['reader']==y['reader'] and x['target']==y['target']
                assert readout.window(x['cells'],2)==readout.window(y['cells'],2)
                assert x['key']==y['key'] and not x['truth'] and y['truth']
            for row in (x,y):
                row['initial_b1_recovered_backwards']=undo(row)
            result.append(dict(distances=ds,empty_second_b1_with_b2=charged,pair=[x,y]))
        return result


def summarize(counts):
    mixed=[k for k,(neg,pos) in counts.items() if neg and pos]
    return dict(keys=len(counts),mixed=len(mixed),
                unavoidable_errors=sum(min(v) for v in counts.values()),
                mixed_empty_second_b1_with_b2=sum(k[2] is None and k[3] for k in mixed))


def main(profile):
    full=profile=='deep'
    model=Forecast()
    blind=evaluate_blind(model)
    scores=defaultdict(Counter)
    strata=defaultdict(Counter)
    changes=defaultdict(Counter)
    counts=defaultdict(dict)
    old_ref={}
    witnesses=Witnesses()
    preps=Counter()
    for group,prep,lo,end in cases(full):
        d=prep[0]
        preps[group]+=1
        bucket=f'{group}_d{d}'
        for h,idx,cells,t,r,_,truth in observations(prep,end,marked=True):
            if h<lo:
                continue
            key=query(cells,t,r)
            guess,distance,old=model.predict(key)
            if key is None:
                assert guess is False and not truth
                scores[bucket]['empty_correct']+=1
                continue
            status=outcome(guess,truth)
            scores[bucket][status]+=1
            strata[f'{bucket}_word{key[-1]}'][status]+=1
            if key[2] is None and key[3]:
                strata[f'{bucket}_charged_empty'][status]+=1
            changes[bucket][outcome(old,truth)+'/'+outcome(distance,truth)+'/'+status]+=1
            for name in (bucket,group,'union'):
                n=counts[name].setdefault(key,[0,0])
                n[int(truth)]+=1
            if group=='reference':
                old_ref[key[:4]]=old_ref.get(key[:4],0)|(2 if truth else 1)
            witnesses.record(key,(h,prep,idx),truth)
    totals={g:sum(sum(v.values()) for k,v in scores.items() if k.startswith(g+'_')) for g in preps}
    previous_mixed=sum(v==3 for v in old_ref.values())
    if full:
        assert totals==dict(reference=207360,impulse=1973760,spectator=2371584,energy=276480,late=143200)
        assert previous_mixed==13 and summarize(counts['reference'])['mixed']==0
    return dict(profile=profile,assertions=dict(calibration_verified=True,blind_forecasts_verified=True,
                complete_grid=True,material_owners_and_parity_agree=True),
                training_keys=model.training_size,preparations=preps,scored=totals,archive_without_word_mixed=previous_mixed,
                blind=blind,scores=scores,subgroups=strata,transitions_old_distance_primary=changes,
                classes={k:summarize(v) for k,v in counts.items()},witnesses=witnesses.report())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=['fast','deep'],required=True)
    print(json.dumps(main(p.parse_args().profile),indent=2))
