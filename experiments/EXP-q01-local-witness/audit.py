"""Test anonymous relay selection against a forecast from the initial cyclic word."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import platform

from witness import CONTACT, N, RELAY, SLOT, START, Witness
from confirm import attempt, old
from exchange import WORDS, prepare

ARCHIVE = Path(__file__).resolve().parents[2] / 'results/RUN-20261130-aa25279b6c56/stdout.txt'
FIELDS = ('case', 'source', 'reader', 'writer', 'write', 'arrival', 'restore', 'refusal_bit', 'control_bit')


def reference_edge(bits):
    # Independent literal cyclic word counts, computed before any simulated loss.
    def count(word, motif):
        wrap = word + word
        return sum(wrap.startswith(motif, i) for i in range(N))

    origin = min(range(N), key=lambda i: bits[i:] + bits[:i])
    neutral, marked = [], []
    for offset in range(N):
        i = (origin + offset) % N
        j = (i+1) % N
        if bits[i] == bits[j]:
            continue
        other = list(bits)
        other[i], other[j] = other[j], other[i]
        other = ''.join(other)
        if count(bits, '1111') == count(other, '1111'):
            neutral.append(i)
            if not count(bits, '01110') and count(other, '01110') == 1:
                marked.append(i)
    return (marked or neutral)[0]


def run(state, **options):
    return attempt(state, station_type=options.pop('station_type', Witness),
                   read_both=True, contact_tick=CONTACT, **options)


def predict(edge, seams, source, reader, disabled=()):
    eligible = set(seams) - {source, reader} - set(disabled)
    writer = min(eligible, key=lambda i: (edge-i) % N)
    write = RELAY + (edge-writer) % N
    arrival = write + (writer-reader) % N
    return writer, write, arrival, write+N


def relay_events(report):
    return [(t, i, action) for t, i, action in report['events'] if t >= RELAY]


def faults(stations, source, reader):
    grant = stations[source]['grant_times']
    assert len(grant) == 2
    start = START + stations[source]['rank'] * SLOT
    return {source: set(grant), reader: set(range(start, start+SLOT))}


def paired(name, state, edge, stations, source, reader, *, native=False):
    writer, write, arrival, restore = predict(edge, stations, source, reader)
    bits = [m & 1 for _, m in state.ring]
    control_bit = bits[(reader+arrival) % N]
    losses = faults(stations, source, reader)
    opts = dict(trace_site=reader, check_native=native)
    bad, held = run(state, erasures=losses, **opts)
    good, _ = run(state, erasures={reader: losses[reader]}, **opts)
    rank = stations[source]['rank']
    for i, s in bad['stations'].items():
        verdicts = [v for _, _, v in s['replies'][rank]]
        assert verdicts == (['ERASURE']*4 if i == reader else ['NO']*4)
    assert not bad['stations'][source]['armed']
    assert all(s['armed'] for i, s in bad['stations'].items() if i != source)
    assert relay_events(bad) == [(write, writer, 'relay_no'), (restore, writer, 'restore_relay')]
    assert not relay_events(good)
    diff = [i for i, (x,y) in enumerate(zip(bad['raw_trace'], good['raw_trace'])) if x != y]
    assert len(bad['raw_trace']) == len(good['raw_trace']) == CONTACT
    assert diff == [arrival, arrival+1], (name, source, reader, diff, arrival)
    refusal_bit = bad['raw_trace'][arrival]
    assert (refusal_bit, good['raw_trace'][arrival]) == (1-control_bit, control_bit)
    assert bad['hold'] and held.same(state) and bad['execution'] == 0 and bad['photons'] == [0,0]
    assert good['matches'] and good['execution'] == 5 and good['length'] == N-5
    assert bad['residual'] == good['residual'] == 0
    return (name, source, reader, writer, write, arrival, restore, refusal_bit, control_bit)


def interventions(state, stations, edge):
    source, reader = 13, 0
    removed, outcomes = [], []
    losses = faults(stations, source, reader)
    for _ in range(4):
        disabled = {stations[i]['rank'] for i in removed}

        class BrokenWriters(Witness):
            def drive(self, tick, pair, veto_sender):
                if RELAY <= tick < RELAY+N and self.plan[0] in disabled:
                    return None
                return super().drive(tick, pair, veto_sender)

        result, _ = run(state, erasures=losses, trace_site=reader, station_type=BrokenWriters)
        events = relay_events(result)
        outcome = dict(disabled=list(removed), events=events, executions=result['execution'],
                       vertices=result['length'], residual=result['residual'], bit720=result['raw_trace'][720])
        outcomes.append(outcome)
        if len(removed) == 3:
            good, _ = run(state, erasures={reader:losses[reader]}, trace_site=reader)
            assert not events and result['execution'] == 1 and result['length'] == 23
            assert result['raw_trace'] == good['raw_trace']
            break
        w, u, v, back = predict(edge, stations, source, reader, removed)
        assert events == [(u,w,'relay_no'),(back,w,'restore_relay')]
        assert result['hold'] and v == 720 and result['raw_trace'][720] == 1
        removed.append(w)
    assert removed == [15, 10, 2]
    masks = {}
    for ticks in [(720,), (721,), (720,721)]:
        erased = {**losses, reader:losses[reader].union(ticks)}
        result, _ = run(state, erasures=erased)
        assert (result['execution'],result['length'],result['hold']) == (
            (1,23,False) if len(ticks)==2 else (0,24,True))
        masks[','.join(map(str,ticks))] = [result[k] for k in ('execution','length','residual')]
    return dict(write_inhibitions=outcomes, erased_reads=masks)


def covariant(state):
    names = {atom: ('atom', 2000 + (7*i)%N) for i,(atom,_) in enumerate(state.ring)}
    ring = tuple((names[n],m) for n,m in state.ring)
    carriers = {names[n]: ep for n,ep in state.carriers.items()}
    for k in range(N):
        turned = old.State(ring[k:]+ring[:k], carriers.copy())
        sites = run(turned)[0]['stations']
        edge = reference_edge(''.join(str(m&1) for _,m in turned.ring))
        trial = paired('rotated', turned, edge, sites, (13-k)%N, (-k)%N)
        assert trial[3:] == ((15-k)%N,705,720,729,1,0)
    return N


def main(profile, csv_path):
    inputs = {}
    for family, raw, start in zip(('A','B'), WORDS, (20,10)):
        word = raw[start:]+raw[:start]
        inputs[family] = word
        inputs[family+'′'] = word[:11]+'12'+word[13:]
    peers = list(json.loads(ARCHIVE.read_text())['held_out']['words'])
    assert len(peers) == len(set(peers)) == 64
    if profile == 'fast':
        peers = peers[:8]
    inputs.update((s,s) for s in peers)
    rows, main_cases = [], {}
    for name, word in inputs.items():
        state = prepare(tuple(map(int,word)), index=0, energy=6)
        edge = reference_edge(''.join(str(m&1) for _,m in state.ring))
        baseline, _ = run(state)
        assert baseline['matches'] and not relay_events(baseline)
        sites = baseline['stations']
        for source, reader in permutations(sites, 2):
            rows.append(paired(name, state, edge, sites, source, reader,
                               native=name in ('A','A′','B','B′') and reader==0))
        if name in ('A','A′','B','B′'):
            main_cases[name] = dict(pairs=20, healthy_photons=baseline['photons'])
        if name == 'A':
            controls = interventions(state, sites, edge)
            rotations = covariant(state)
    columns = list(zip(*rows))
    if csv_path:
        with csv_path.open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(FIELDS)
            writer.writerows(rows)
    digest = sha256(json.dumps(rows,ensure_ascii=False,separators=(',',':')).encode()).hexdigest()
    return dict(profile=profile, assertions=dict(
            ordered_placements=len(rows)==20*(4+len(peers)), all_refusals_hold=True,
            all_healthy_match_named_contact=True, every_raw_difference_forecast=True,
            writer_inhibitions=len(controls['write_inhibitions'])==4,
            each_single_sample_suffices=len(controls['erased_reads'])==3, rotation_renaming=rotations==24),
        main_cases=main_cases, frozen_words=len(peers), placement_pairs=len(rows),
        write_range=[min(columns[4]),max(columns[4])], arrival_range=[min(columns[5]),max(columns[5])],
        restore_range=[min(columns[6]),max(columns[6])], first_refusal_bits=dict(Counter(columns[7])),
        example=dict(zip(FIELDS,next(r for r in rows if r[:3]==('A',13,0)))),
        controls=controls, rotated_renamed_cases=rotations, all_rows_sha256=digest,
        contact_tick=CONTACT, dependencies={'python':platform.python_version()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), default='deep')
    parser.add_argument('--csv', type=Path)
    args = parser.parse_args()
    result = main(args.profile, args.csv)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
