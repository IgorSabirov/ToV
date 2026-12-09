"""Direct erasures on both coordinates of an existing 01/10 receipt."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import platform
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-confirm'))
from confirm import CONTACT, SLOT, START, attempt
from exchange import WORDS, prepare


def trial(word, name):
    state = prepare(word, index=0, energy=6)
    old, _ = attempt(state, check_native=True)
    new, _ = attempt(state, read_both=True, check_native=True)
    assert old['matches'] and new['matches'] and old['events'] == new['events']
    assert new['photons'] == old['photons'] and CONTACT == 720
    denied, _ = attempt(state, read_both=True, veto_sender=True)
    assert denied['hold'] and not denied['events']
    totals = Counter()
    by_lost = {n:Counter() for n in range(5)}
    example = None
    for sender, station in old['stations'].items():
        rank = station['rank']
        lost_grant = set(station['grant_times'])
        assert len(lost_grant) == 2
        for reader, obs in old['stations'].items():
            if reader == sender:
                continue
            single = {t for t,_,_ in obs['replies'][rank]}
            both = [t for t,_,_ in new['stations'][reader]['replies'][rank]]
            assert len(single) == 2 and len(both)==4 and single < set(both)
            faults = {sender:lost_grant,reader:single}
            old_failure,_ = attempt(state,erasures=faults)
            fixed, held = attempt(state,read_both=True,erasures=faults,check_native=example is None)
            assert old_failure['execution']==1 and fixed['execution']==0 and fixed['hold'] and held.same(state)
            readings = fixed['stations'][reader]['replies'][rank]
            assert sorted(v for _,_,v in readings) == ['ERASURE','ERASURE','NO','NO']
            assert fixed['photons']==[0,0] and fixed['residual']==0
            retry,_ = attempt(held,read_both=True)
            assert retry['matches'] and retry['photons'] == old['photons']
            totals['old_partial_fixed_with_retry'] += 1
            for n in range(5):
                for mask in combinations(both,n):
                    missed = {sender:lost_grant, reader:set(mask)}
                    out,_ = attempt(state,read_both=True,erasures=missed)
                    expected = 1 if n==4 else 0
                    assert out['execution']==expected and out['hold']==(n<4)
                    by_lost[n][out['execution']] += 1
            # Full slot knockout, including the write/restore laps. Compare all
            # 720 actual raw samples at this receiver to the all-ready control.
            blackout=set(range(START+rank*SLOT, START+(rank+1)*SLOT))
            args=dict(read_both=True,trace_site=reader)
            good,_ = attempt(state,erasures={reader:blackout},**args)
            bad,_ = attempt(state,erasures={sender:lost_grant,reader:blackout},**args)
            assert good['matches'] and bad['execution']==1
            assert good['raw_trace']==bad['raw_trace'] and len(bad['raw_trace'])==CONTACT
            assert sum(bit is None for bit in bad['raw_trace']) == SLOT
            assert good['stations'][reader]==bad['stations'][reader]
            # The reader's own role, baseline, writes and contact decision also agree.
            assert [e for e in good['events'] if e[1]==reader] == [e for e in bad['events'] if e[1]==reader]
            totals['indistinguishable_full_slots'] += 1
            if example is None or (name=='A' and (sender,reader)==(13,0)):
                example=dict(sender=sender, reader=reader, rank=rank,
                    lost_final=sorted(lost_grant), lost_reply=sorted(single), local=readings,
                    old_merges=old_failure['execution'], new_merges=fixed['execution'],
                    repeated_contact_photons=retry['photons'], all_erased_merges=bad['execution'],
                    erased_interval=[min(blackout),max(blackout)+1], equal_raw_samples=CONTACT)
    return dict(case=name,totals=dict(totals),counts_by_erased={n:dict(v) for n,v in by_lost.items()},example=example)


def main(profile):
    results=[]
    for family,w,c in zip(('A','B'),WORDS,(20,10)):
        word=tuple(map(int,w[c:]+w[:c]))
        assert word[11:13]==(2,1)
        for name,prep in ((family,word),(family+'′',word[:11]+(1,2)+word[13:])):
            results.append(trial(prep,name))
    checks=dict(old_pairs=sum(r['totals']['old_partial_fixed_with_retry'] for r in results)==80,
                raw_histories=sum(r['totals']['indistinguishable_full_slots'] for r in results)==80,
                all_fault_masks=sum(sum(sum(v.values()) for v in r['counts_by_erased'].values()) for r in results)==1280)
    return dict(profile=profile,assertions=checks,cases=results,dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    d=main(p.parse_args().profile)
    print(json.dumps(d,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(d['assertions'].values()) else 1)
