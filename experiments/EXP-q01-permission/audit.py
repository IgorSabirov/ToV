"""Verify named contacts, lost readings, carrier-only replay and a bounded failure."""
import argparse
import json
import platform
from collections import Counter
from itertools import combinations
from random import Random

from permission import CONTACT, N, MARK, R, four, gaps, price, simulate, windows
from exchange import WORDS, slots
from signal_trace import Names, keys, label_gap


def local_symbol(mask):
    return {1: 0, 3: 1, 2: 2}.get(mask)


def first_native(word):
    prepared = R['named'](word)
    mid = R['interact'](prepared, (1,-1))
    result = R['forward'](prepared, (1,-1))
    destinations, _ = slots(mid)
    counts = Counter()
    for site, (name, mask) in enumerate(prepared):
        if mask != 1:
            continue
        old_owner = destinations[(1,name)]
        actual_owner = (old_owner-1) % len(result)
        near = result[(actual_owner+1) % len(result)][1]
        assert result[actual_owner][1] & 1 and local_symbol(near) == label_gap(word,site)
        counts[near] += 1
    return counts


def native_at_receiver(word):
    # Origin IDs stay with the audit tracer. The candidate reader sees only the
    # mask of the next vertex at an actual a/b meeting, as in the one-step formula.
    names = Names()
    interact, transport = names.reference('interact'), names.reference('transport')
    ring = tuple((names.intern('atom', i), m) for i,m in enumerate(word))
    a_ids = [i if m == 1 else None for i,m in enumerate(word)]
    b_ids = [i if m == 2 else None for i,m in enumerate(word)]
    receipts = []
    for tick in range(1,121):
        ports = {}
        for node,a,b in zip(ring,a_ids,b_ids):
            ka,kb = keys(names,node)
            if a is not None:
                ports[1,ka] = a
            if b is not None:
                ports[2,kb] = b
        middle = interact(ring,(1,-1))
        a_mid, b_ids = [], []
        for node in middle:
            ka,kb = keys(names,node)
            a_mid.append(ports[1,ka] if node[1]&1 else None)
            b_ids.append(ports[2,kb] if node[1]&2 else None)
        ring = transport(middle,2)
        a_ids = a_mid[1:] + a_mid[:1]
        anchor = b_ids.index(0)
        source = a_ids[anchor]
        if source is not None:
            next_mask = ring[(anchor+1)%len(ring)][1]
            observed, expected = local_symbol(next_mask), label_gap(word,source)
            receipts.append(dict(t=tick, origin=source, mask=next_mask, read=observed, expected=expected))
            if len(receipts) == 12:
                break
    assert len(receipts)==len({r['origin'] for r in receipts})==12
    return dict(correct=sum(r['read']==r['expected'] for r in receipts),receipts=receipts)


def held_out():
    # Fixed-order random sampling in the same controlled sector. Do not filter by marker.
    rng = Random(73041)
    tested = {}
    while len(tested) < 64:
        ones = set(rng.sample(range(1,23),11)) | {23}
        word = tuple(1 if i in ones else 2 for i in range(N))
        bits = [m&1 for m in word]
        if four(bits) not in (3,4) or price(gaps(bits)) not in (0,1,2):
            continue
        if sum(word[i]==1 and word[(i+1)%N]==2 for i in range(N)) != 5 or word in tested:
            continue
        r = simulate(word)
        assert r['named_contact_matches_reference'] or (not r['ready'] and r['named_hold_matches_reference'])
        assert r['graph_energy_residual']==0
        status = ('contact' if r['ready'] else 'marker_already_present'
                  if MARK in windows(bits,5) else 'no_neutral_write')
        tested[word] = status
    return dict(seed=73041, results=dict(Counter(tested.values())),
                words={''.join(map(str,w)):s for w,s in tested.items()})



def compact(r):
    return {k: r[k] for k in ('q','ready','length','photons','graph_energy_residual',
                               'named_contact_matches_reference','named_hold_matches_reference')}


def run():
    result = {}
    totals = dict(baseline=0, miss_one=0, miss_offers=0, late_blackout=0, sender_veto=0)
    for name, original, centre in zip(('A','B'), WORDS, (20,10)):
        w = tuple(map(int, original[centre:]+original[:centre]))
        assert w[11:13] == (2,1)
        for case, word in ((name,w), (name+"′",w[:11]+(1,2)+w[13:])):
            bits = tuple(m & 1 for m in word)
            base = simulate(word)
            assert len(base['seam_rows']) == base['ready'] == 5 and base['length'] == 19
            assert base['named_contact_matches_reference'] and base['graph_energy_residual'] == 0
            assert MARK not in windows(bits,5)
            assert [x['action'] for x in base['changes']] == ['send','restore']
            totals['baseline'] += 1
            off = simulate(word, veto_sender=True)
            assert off['ready'] == 0 and off['named_hold_matches_reference'] and not off['changes']
            totals['sender_veto'] += 1
            controls = []
            for site, record in base['seam_rows'].items():
                for phase in ('offer','grant'):
                    marked = record['reads'][phase]
                    assert len(marked) == 2 and marked[1]-marked[0] == N
                    delayed = simulate(word,lost_at=site,loss=phase+'_first')
                    assert delayed['seam_rows'][site]['reads'][phase] == marked[1:]
                    assert delayed['named_contact_matches_reference'] and delayed['ready'] == 5
                    assert all(delayed['seam_rows'][i]['reads']==base['seam_rows'][i]['reads']
                               for i in base['seam_rows'] if i != site)
                    totals['miss_one'] += 1
                stop = simulate(word,lost_at=site,loss='offer_all')
                assert stop['ready'] == 0 and stop['named_hold_matches_reference']
                assert stop['graph_energy_residual'] == 0 and stop['photons'] == [0,0]
                assert [c['action'] for c in stop['changes']] == ['send','withdraw']
                assert stop['changes'][-1]['site'] == site
                totals['miss_offers'] += 1
                broken = simulate(word,lost_at=site,loss='grant_all')
                assert broken['ready'] == 4 and broken['length'] == 20
                assert not broken['named_contact_matches_reference']
                totals['late_blackout'] += 1
                controls.append(dict(site=site, withdrawn_at=stop['changes'][-1]['t'],
                                     missed_both_final=compact(broken)))
            result[case] = dict(native_first=dict(first_native(word)), native_at_meetings=native_at_receiver(word),
                                initial_word=''.join(map(str,word)), ordinary=base,
                                veto_sender=compact(off), controls=controls)
    native_words = 0
    native_symbols = Counter()
    for length in (6,8,10,12):
        for ones in combinations(range(length),length//2):
            native_symbols.update(first_native(tuple(1 if i in ones else 2 for i in range(length))))
            native_words += 1
    return result, totals, dict(words=native_words, mask_counts=dict(native_symbols)), held_out()


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--profile',choices=['fast','deep'],default='deep')
    profile = ap.parse_args().profile
    result, totals, native, independent = run()
    checks = dict(
        native_local_code=native['words'] == 1266,
        held_out_words=len(independent['words']) == 64,
        prices=[result[k]['ordinary']['q'] for k in ('A','A′','B','B′')] == [2,1,0,1],
        checked_controls=totals == dict(baseline=4, miss_one=40, miss_offers=20,
                                         late_blackout=20, sender_veto=4),
    )
    report = dict(profile=profile, contact_after_Q=CONTACT, results=result, counts=totals,
                  native_first=native, held_out=independent, assertions=checks,
                  dependencies={'python': platform.python_version()})
    print(json.dumps(report, ensure_ascii=False, indent=2))
    raise SystemExit(0 if all(checks.values()) else 1)
