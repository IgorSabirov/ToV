"""Recognize a particular b1 with a single local bit carried by a1."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import runpy
import sys

EXP = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXP/'EXP-q10-meeting-pulse'), str(EXP/'EXP-q10-local-arrival')]
from arrival import TABLES, contact, owners_at_I, owners_at_Q, prepare, transport
from optics import run as optical_run

setup = runpy.run_path(str(EXP/'EXP-q10-local-arrival/check.py'))['setup']
ARCHIVE = EXP.parent/'results/RUN-20261130-fe055dbb1d65/stdout.txt'


def read_partner(bit, phase, word):
    occupied = bool(word & 2)
    if phase == 'Q' and occupied:
        bit = not bit
    return bit, bit and occupied


def step(state, phase, table):
    if phase == 'I':
        updated = contact(state,shell_for_cost=table)
        return updated, owners_at_I(state,updated)
    updated = transport(state)
    return updated, owners_at_Q(state,updated)


def extended_census(profile):
    end = 24 if profile=='deep' else 12
    momenta = range(-2,3) if profile=='deep' else range(-1,2)
    masks = (1,3,5,7)
    totals = {'launch_veto':Counter(), 'two_joins':Counter()}
    for d,a,b,j,k,table in product((2,3),masks,masks,momenta,momenta,TABLES.values()):
        word,left,right = setup(d,(a,b))
        state = prepare(word,[(3,j),(3,k)])
        # Each receiver starts just to the left of its own b1. Track both directions.
        readers = [(state.ring[pos][0],1) for pos in (left,right)]
        partners = [(state.ring[pos+1][0],2) for pos in (right,left)]
        bits = [False,False]
        previous = [False,False]
        for h in range(end+1):
            phase = 'Q' if h%2 else 'I'
            updated,owners = step(state,phase,table)
            if h == 0:
                group = 'two_joins' if len(updated.ring)==len(state.ring)-2 else 'launch_veto'
                counts = totals[group]
                counts['directed_histories'] += 2
            readers = [owners[p] for p in readers]
            partners = [owners[p] for p in partners]
            for index, ((reader,_),(partner,_)) in enumerate(zip(readers,partners,strict=True)):
                pos = next(i for i,(n,w) in enumerate(updated.ring) if n==reader)
                word = updated.ring[pos][1]
                bits[index],signal = read_partner(bits[index],phase,word)
                # Reference names and scans never enter read_partner.
                ordered = updated.ring[pos:]+updated.ring[:pos]
                first = next(n for n,w in ordered if w&2)
                assert bits[index] == (first==partner)
                assert signal == (partner==reader)
                counts['samples'] += 1
                counts['positive'] += int(signal)
                counts['onsets'] += int(signal and not previous[index])
                counts['exits'] += int(not signal and previous[index])
                previous[index] = signal
            state = updated
    return totals


def archive_replay():
    archive = json.loads(ARCHIVE.read_text())
    optical = {}
    max_error = 0.
    checked = 0
    for key,record in archive['native'].items():
        bit = False
        rows = []
        for row in record['trace']:
            bit,signal = read_partner(bit,row['phase'],row['word'])
            assert signal == row['overlap']
            checked += 1
            rows.append(dict(h=row['h'],phase=row['phase'],common=signal,
                             source={'carrier':row['reader_carrier']}))
        if key in ('2_A_native','3_A_native'):
            hit = next(r['h'] for r in rows if r['common'])
            end = next(r['h'] for r in rows[hit:] if not r['common'])
            for ratio in (1.,.125):
                name = f'd{key[0]}_iq{ratio}'
                measured = optical_run(rows,dict(hit=hit,end=end),ratio,1)
                old = archive['optical'][name][1]
                diffs = [abs(measured['first_pulse'][k]['area']-old['first_pulse'][k]['area'])
                         for k in ('on','off')]
                for window,det in measured['receiver'].items():
                    diffs.extend(abs(x-y) for x,y in zip(det['proper_stamps'],
                                 old['receiver'][window]['proper_stamps'],strict=True))
                max_error = max(max_error,*diffs)
                optical[name] = dict(onset=hit,exit=end,first_pulse=measured['first_pulse'],
                                     receivers=measured['receiver'])
    assert max_error < 1e-10
    far = archive['native']['3_A_native']['trace']
    pair = [far[h] for h in (9,17)]
    for k in ('phase','word','reader_carrier'):
        assert pair[0][k] == pair[1][k]
    assert [r['overlap'] for r in pair] == [False,True]
    return checked,pair,optical,max_error


def third_carrier_control():
    state = prepare([3,3,3])
    reader,partner = (state.ring[0][0],1),(state.ring[-1][0],2)
    bit = False
    results = []
    for phase in ['I','Q']*3:
        state,mapping = step(state,phase,TABLES['A'])
        reader,partner = mapping[reader],mapping[partner]
        word = dict(state.ring)[reader[0]]
        bit,signal = read_partner(bit,phase,word)
        results.append(dict(phase=phase,word=word,signal=signal,actual=reader[0]==partner[0]))
    assert all(r['signal']==r['actual'] for r in results[:-1])
    assert results[-1]['signal'] and not results[-1]['actual']
    return results


def main(profile):
    checked,pair,optical,max_error = archive_replay()
    census = extended_census(profile)
    expected = (2896,304) if profile=='deep' else (1060,92)
    assert (census['two_joins']['directed_histories'],census['launch_veto']['directed_histories']) == expected
    assert sum(c['samples'] for c in census.values()) == sum(expected)*(25 if profile=='deep' else 13)
    negative = third_carrier_control()
    print(json.dumps(dict(assertions=dict(named_gate=True,nearest_b1_memory=True,veto_included=True,
                         instantaneous_collision=True,archived_optics=True,third_carrier_counterexample=True),
                         profile=profile,census=census,archive_samples=checked,coincident_readings=pair,
                         local_optics=optical,max_difference_to_archive=max_error,three_b1_control=negative,
                         physical_source=None,physical_measurements=None),indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    main(parser.parse_args().profile)
