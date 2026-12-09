"""Exercise message loss at the raw port and replay all single-receiver erasure patterns."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import platform
from random import Random

from confirm import CONTACT, SEAMS, START, GRANT, OFFER, attempt, classify, permits, R, old
from exchange import WORDS, prepare
from permission import simulate as previous


def damaged(times, mask):
    return {t for k,t in enumerate(times) if mask & (1<<k)}


def status(x):
    return ('commit' if x['matches'] else 'hold' if x['hold'] else 'partial')


def compact(x):
    return {key:x[key] for key in ('execution','length','residual','hold','matches','photons')}


def check_atomic(x):
    assert (x['execution'],status(x)) in ((5,'commit'),(0,'hold'))
    assert x['residual'] == 0


def replay_erasures(station, other_count):
    # Reading acknowledgements never changes what this or any other sender writes.
    # Any of the ten actual raw observations can be lost at this receiver.
    options = []
    for row in station['replies']:
        assert len(row) == 2
        values = []
        for lost in range(4):
            verdicts = [classify(None if lost & (1<<i) else bit, station['baseline_bit'])
                        for i, (_,bit,_) in enumerate(row)]
            values.append(permits(True,verdicts))
        options.append(values)
    counts = Counter()
    for keep in product(*options):
        n = other_count + int(station['armed'] and all(keep))
        counts[n] += 1
    assert set(counts) <= {0,SEAMS}
    return counts


def test_case(start, profile):
    success,_ = attempt(start,check_native=True)
    assert success['matches'] and success['execution']==SEAMS
    positions = list(success['stations'])
    writes = {i for _,i,a in success['events'] if a=='write_yes'}
    assert writes == set(positions)
    assert all(len(s['replies'])==SEAMS and all(len(row)==2 and all(v=='YES' for _,_,v in row) for row in s['replies'])
               for s in success['stations'].values())
    no_send,_ = attempt(start,veto_sender=True)
    assert no_send['hold'] and not no_send['events']
    witness = []
    replay_counts = Counter()
    pattern_count = 0
    for site, read in success['stations'].items():
        before, grant = read['offer_times'], read['grant_times']
        assert len(before)==len(grant)==2
        formerly = previous(tuple(R['word'](start.ring)),lost_at=site,loss='grant_all')
        assert formerly['ready']==4 and formerly['length']==20
        late, held_state = attempt(start,erasures={site:set(grant)},check_native=True)
        assert late['hold'] and late['execution']==0
        assert sum(action=='write_yes' for _,_,action in late['events'])==4
        slot = read['rank']
        assert all([v for _,_,v in s['replies'][slot]]==['NO','NO'] for s in late['stations'].values())
        recovered,_ = attempt(held_state,check_native=True)
        assert recovered['matches'] and recovered['photons']==success['photons']
        # The actual pre-Q output of the failed interaction is passed into the next epoch.
        # No matter, names, energy or momenta are prepared again.
        witness.append(dict(site=site,slot=slot,old_execution=formerly['ready'],loss=compact(late),
                            retry=compact(recovered),voted_no_at_payer=late['stations'][0]['replies'][slot]))
        for phase in (before,grant):
            one,_ = attempt(start,erasures={site:{phase[0]}})
            assert one['matches']
        early,_ = attempt(start,erasures={site:set(before)})
        assert early['hold']
        for t in (OFFER.start,GRANT.start,START):
            cutoff,_ = attempt(start,silent_since={site:t})
            assert status(cutoff)==('commit' if t==START else 'hold')
            check_atomic(cutoff)
        # Test the very last receipt separately, on the raw bit, at every site.
        last = {t for t,_,_ in read['replies'][-1]}
        omitted,_ = attempt(start,erasures={site:last})
        assert omitted['matches']
        assert [v for _,_,v in omitted['stations'][site]['replies'][-1]]==['ERASURE']*2
        early_masks = range(4) if profile=='deep' else (0,3)
        for offer_mask, grant_mask in product(early_masks,repeat=2):
            x,_ = attempt(start,erasures={site:damaged(before,offer_mask)|damaged(grant,grant_mask)})
            check_atomic(x)
            other = sum(s['commit'] for i,s in x['stations'].items() if i!=site)
            replay_counts.update(replay_erasures(x['stations'][site],other))
            pattern_count += 1
    # Direct un-factored executions with masks across all three observation phases.
    rng = Random(417)
    for i in range(48):
        site = positions[i % SEAMS]
        s = success['stations'][site]
        mask = rng.randrange(1 << 14)
        blocked = damaged(s['offer_times']+s['grant_times']+
                          [t for row in s['replies'] for t,_,_ in row],mask)
        x,_ = attempt(start,erasures={site:blocked})
        expect = (mask & 3)!=3 and ((mask>>2) & 3)!=3
        assert x['matches']==expect and x['hold']!=expect
    # Rotating the list changes none of the physical recipients or final named states.
    _, settled = attempt(start)
    for k in range(1,24):
        rotated = old.State(start.ring[k:]+start.ring[:k],start.carriers.copy())
        x, after = attempt(rotated)
        assert x['matches'] and after.same(settled)
    # Repeated total loss returns the same actual matter until the receiver recovers.
    site = positions[-1]
    continuing = start
    for _ in range(3):
        failed, continuing = attempt(continuing,silent_since={site:GRANT.start})
        assert failed['hold'] and continuing.same(start)
    resumed,_ = attempt(continuing)
    assert resumed['matches']
    # Minimal two-site counterexample: k misses grants, j loses both readings of
    # k's NO. All other return slots (including any later ones) are left intact.
    k = next(i for i,s in success['stations'].items() if s['rank']==SEAMS-1)
    j = next(i for i in positions if i!=k)
    g = success['stations'][k]['grant_times']
    ack = success['stations'][j]['replies'][SEAMS-1]
    partial,_ = attempt(start,erasures={k:set(g),j:{t for t,_,_ in ack}},check_native=True)
    assert partial['execution']==1 and partial['stations'][j]['commit'] and status(partial)=='partial'
    return dict(baseline=success, old_and_new=witness, physical_offer_grant_patterns=pattern_count,
                replayed_execution=dict(replay_counts),
                two_site_counterexample=dict(unarmed=k,misses_no=j,result=compact(partial)))


def main(profile):
    cases={}
    for family,raw,centre in zip(('A','B'),WORDS,(20,10)):
        word = tuple(map(int,raw[centre:]+raw[:centre]))
        assert word[11:13]==(2,1)
        for key, w in ((family,word),(family+'′',word[:11]+(1,2)+word[13:])):
            cases[key] = test_case(prepare(w,index=0,energy=6),profile)
    # Independent words and sender choice frozen in the preceding experiment.
    journal=Path(__file__).resolve().parents[2]/'results/RUN-20261130-aa25279b6c56/stdout.txt'
    peers=json.loads(journal.read_text())['held_out']['words']
    extra=Counter()
    source_audit=Counter()
    for raw,old_status in peers.items():
        word=tuple(map(int,raw))
        state=prepare(word,index=0,energy=6)
        out,_=attempt(state)
        check_atomic(out)
        old_trace = previous(word,veto_sender=True)
        off,_ = attempt(state,veto_sender=True)
        assert off['hold'] and not off['events']
        if old_trace['ready']:
            source_audit['old_veto_ignored'] += 1
            assert old_status=='contact' and not old_trace['changes']
        else:
            source_audit[old_status] += 1
        extra[status(out)]+=1
    counts=Counter()
    for x in cases.values():
        counts.update(x['replayed_execution'])
    n=327680 if profile=='deep' else 81920
    checks=dict(old_failures_fixed=all(len(x['old_and_new'])==5 for x in cases.values()),
                no_partial_single_receiver=set(counts)=={0,5} and sum(counts.values())==n,
                independent_inputs=extra=={'commit':64} and source_audit['old_veto_ignored']==15)
    return dict(profile=profile,assertions=checks,contact_after_Q=CONTACT,cases=cases,
                single_receiver_outcomes=dict(counts),previously_frozen_words=dict(extra), previous_sender_check=dict(source_audit),
                dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    d=main(p.parse_args().profile)
    print(json.dumps(d,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(d['assertions'].values()) else 1)
