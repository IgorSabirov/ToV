"""Secondary transfer of the exact, labeled long-series inputs to four other impulses."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import product
import json
from word_reader import HERE, observations, query, initial_word
import runpy

cases=runpy.run_path(str(HERE/'check.py'))['cases']


def exact_reference():
    reference={}
    for group,prep,lo,end in cases(True):
        if group!='reference':
            break
        for h,idx,c,t,r,_,truth in observations(prep,end,marked=True):
            key=query(c,t,r)
            if key is not None:
                assert reference.setdefault(key,truth)==truth
    assert len(reference)==20236
    return reference


def main():
    reference=exact_reference()
    frozen=sha256('\n'.join(sorted(json.dumps([*k,v],separators=(',',':')) for k,v in reference.items())).encode()).hexdigest()
    counts=defaultdict(Counter)
    for d,masks,js,table in product((2,3),product(range(16),repeat=2),((0,1),(1,0),(0,-1),(-1,0)),('A','B')):
        if all(m in (1,3,5,7) for m in masks):
            continue
        prep=d,initial_word(d,masks),js,(3,3),table
        for h,idx,c,t,r,_,truth in observations(prep,48,marked=True):
            key=query(c,t,r)
            if key is None:
                assert not truth
                counts[d]['empty_correct']+=1
            else:
                guess=reference.get(key)
                status='unknown' if guess is None else ('correct' if guess==truth else 'wrong')
                counts[d][status]+=1
    assert sum(sum(v.values()) for v in counts.values())==376320
    # Score the immutable exact table on the four deposited preparations as well.
    deposited = json.loads((HERE / 'predictions.json').read_text())
    guesses = [reference.get(tuple(row['key'])) for row in deposited]
    audit = json.loads((HERE / 'blind-audit.json').read_text())
    ledger = [row for prep in audit for row in prep['rows']]
    on_deposited = Counter()
    for p, guess, row in zip(deposited, guesses, ledger, strict=True):
        assert p['h'] == row['h'] and p['prediction'] == row['prediction']
        on_deposited['unknown' if guess is None else ('correct' if guess == row['truth'] else 'wrong')] += 1
    return dict(reference_keys=len(reference),reference_sha256=frozen,half_steps=[0,48],counts=counts,
                exact_table_on_64=on_deposited)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
