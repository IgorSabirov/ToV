"""Replay frozen forecasts with loss of the first passage and a 24/48-tick lifetime."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
from itertools import groupby, permutations
import json
from pathlib import Path
import platform
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'EXP-q01-local-witness'))
from witness import CONTACT, N, RELAY, SLOT, START, Witness
from confirm import attempt
from exchange import WORDS, prepare

FORECASTS = HERE.parent / 'EXP-q01-local-witness/placements.csv'


class TwoLapWitness(Witness):
    restore_laps = 2


def run(state, controller, **options):
    return attempt(state, station_type=controller, read_both=True, contact_tick=CONTACT, **options)


def inspect_pair(state, sites, optics, schedule, controller, erased, expected_offsets,
                 *, direct=False, extended_blackout=False):
    source, reader, writer, write, arrival, veto_bit, baseline_bit = schedule
    start = START + sites[source]['rank'] * SLOT
    blackout = set(range(start, arrival+N if extended_blackout else start+SLOT))
    missing = blackout.union(erased)
    kwargs = dict(trace_site=reader, check_native=direct)
    bad, held = run(state, controller, erasures={source:set(sites[source]['grant_times']),
                                                 reader:missing}, **kwargs)
    good, _ = run(state, controller, erasures={reader:missing}, **kwargs)
    restore = write + controller.restore_laps * N
    events = [e for e in bad['events'] if e[0] >= RELAY]
    assert events == [(write,writer,'relay_no'),(restore,writer,'restore_relay')]
    assert not [e for e in good['events'] if e[0] >= RELAY]
    bt, gt = bad['raw_trace'], good['raw_trace']
    assert len(bt) == len(gt) == CONTACT
    diffs = [i for i,(b,g) in enumerate(zip(bt,gt)) if b != g]
    assert diffs == [arrival+j for j in expected_offsets]
    assert all(bt[t] is None and gt[t] is None for t in missing)
    assert all(bt[t] == (veto_bit if j == N else 1-veto_bit) and
               gt[t] == (baseline_bit if j == N else 1-baseline_bit)
               for j,t in zip(expected_offsets,diffs))
    assert good['matches'] and good['execution'] == 5 and good['length'] == 19
    assert good['photons'] == optics and good['residual'] == 0
    assert [i for i,s in bad['stations'].items() if s['commit']] == ([] if diffs else [reader])
    if diffs:
        assert bad['hold'] and held.same(state) and bad['execution'] == 0
        assert bad['photons'] == [0,0] and bad['length'] == 24 and bad['residual'] == 0
    else:
        assert bad['execution'] == 1 and bad['length'] == 23
        assert bad['stations'][reader] == good['stations'][reader]
    return dict(differences=diffs, bits_at_repeat=[bt[arrival+N:arrival+N+2],gt[arrival+N:arrival+N+2]],
                events=events, exact_hold=bad['hold'], healthy_matches=good['matches'],
                executions=[bad['execution'],good['execution']], vertices=[bad['length'],good['length']],
                photons=[bad['photons'],good['photons']], residual_h=[bad['residual'],good['residual']])


def load_forecasts():
    with FORECASTS.open() as f:
        records = list(csv.DictReader(f))
    groups = {k:list(rows) for k,rows in groupby(records, key=lambda row:row['case'])}
    assert len(groups) == 68 and sum(map(len,groups.values())) == len(records) == 1360
    return groups


def inputs():
    primaries = {}
    for name,raw,start in zip(('A','B'),WORDS,(20,10)):
        word = raw[start:]+raw[:start]
        assert word[11:13] == '21'
        primaries[name] = word
        primaries[name+'′'] = word[:11]+'12'+word[13:]
    return primaries


def audit(profile, csv_path):
    primaries = inputs()
    forecasts = load_forecasts()
    totals, old_residuals = Counter(), Counter()
    sample, continuous = {}, {}
    output = io.StringIO()
    table = csv.writer(output, lineterminator='\n')
    table.writerow(('case','source','reader','writer','write','repeat','second_bit_tick','restore',
                    'veto_bit','healthy_bit','old_merges','two_lap_merges','erase_early_merges',
                    'erase_late_merges','erase_both_merges','healthy_merges','partial_residual_h'))
    repeat_ticks, restore_ticks = [], []
    for name, records in forecasts.items():
        if profile == 'fast' and name not in primaries:
            continue
        word = primaries.get(name,name)
        state = prepare(tuple(map(int,word)),index=0,energy=6)
        baseline,_ = run(state,Witness)
        sites = baseline['stations']
        assert len(records)==20
        assert {(int(r['source']),int(r['reader'])) for r in records} == set(permutations(sites,2))
        assert all(len(s['grant_times'])==2 for s in sites.values())
        for r in records:
            keys = ('source','reader','writer','write','arrival','refusal_bit','control_bit')
            schedule = tuple(int(r[key]) for key in keys)
            k, reader, w, u, v, b, h = schedule
            assert int(r['restore']) == u+N and h == 1-b
            first = {v,v+1}
            second = v+N
            scenarios = (
                ('old',Witness,first,()),
                ('two_laps',TwoLapWitness,first,(N,N+1)),
                ('lose_early',TwoLapWitness,first|{second},(N+1,)),
                ('lose_late',TwoLapWitness,first|{second+1},(N,)),
                ('lose_both',TwoLapWitness,first|{second,second+1},()),
            )
            named_example = (name,k,reader) == ('A',13,0)
            options = {}
            for tag,cls,lost,visible in scenarios:
                result = inspect_pair(state,sites,baseline['photons'],schedule,cls,lost,visible,
                                      direct=named_example)
                options[tag] = result
                totals[tag] += 1
            assert options['old']['residual_h'] == options['lose_both']['residual_h']
            old_residuals[options['old']['residual_h'][0]] += 1
            seen = options['two_laps']
            repeat_ticks.append(seen['differences'][0])
            restore_ticks.append(seen['events'][-1][0])
            if named_example:
                sample = options
                continuous = inspect_pair(state,sites,baseline['photons'],schedule,TwoLapWitness,
                                          first,(N,N+1),direct=True,extended_blackout=True)
                assert continuous == seen
            table.writerow((name,k,reader,w,u,*seen['differences'],seen['events'][-1][0],
                            *[seq[0] for seq in seen['bits_at_repeat']],
                            *[options[tag]['executions'][0] for tag, *_ in scenarios],
                            seen['executions'][1],options['old']['residual_h'][0]))
    passed = 80 if profile=='fast' else 1360
    csv_bytes = output.getvalue().encode()
    if csv_path:
        csv_path.write_bytes(csv_bytes)
    checks = dict(all_placements=len(repeat_ticks)==passed,
                  matched_trajectories_per_condition=len(totals)==5 and set(totals.values())=={passed},
                  forecast_A=sample['two_laps']['bits_at_repeat']==[[1,0],[0,1]] and
                             sample['two_laps']['events']==[(705,15,'relay_no'),(753,15,'restore_relay')],
                  old_control_A=sample['old']['events'][-1][0]==729 and sample['old']['bits_at_repeat']==[[0,1],[0,1]],
                  blackout_600_to_744=continuous['exact_hold'] and continuous['differences']==[744,745],
                  last_restore_before_contact=max(restore_ticks)<CONTACT)
    if profile=='deep':
        checks['frozen_time_bounds'] = (min(repeat_ticks),max(repeat_ticks),max(restore_ticks))==(722,757,762)
    return dict(profile=profile,assertions=checks,placements=passed,contact=CONTACT,
                matched_pairs_by_scenario=dict(totals),partial_residuals_h=dict(sorted(old_residuals.items())),
                first_repeat_range=[min(repeat_ticks),max(repeat_ticks)],
                restore_range=[min(restore_ticks),max(restore_ticks)],example_A=sample,
                continuous_blackout_A=continuous,placements_csv_sha256=sha256(csv_bytes).hexdigest(),
                dependencies={'python':platform.python_version()})


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    p.add_argument('--csv',type=Path)
    args = p.parse_args()
    report = audit(args.profile,args.csv)
    print(json.dumps(report,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
