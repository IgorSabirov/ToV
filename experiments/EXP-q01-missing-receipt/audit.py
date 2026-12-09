"""Same physical A, two source histories, one local missing-slot rule."""
import argparse
import csv
import json
from pathlib import Path
import platform

from missing import N, RELAY, SLOT, START, ReceiptSeam
from witness import CONTACT
from confirm import R, attempt, old
from exchange import WORDS, forward, prepare

FORECASTS = Path(__file__).resolve().parents[1] / 'EXP-q01-local-witness/placements.csv'


def trial(state, losses=None, *, disable_new_write=None, native=False):
    observed = []

    class Probe(ReceiptSeam):
        def learn(self, tick, sample):
            self.last_input = sample
            granted = self.granted
            super().learn(tick, sample)
            if granted and not self.granted:
                self.revoked.append((tick, sample))

        def drive(self, tick, pair, veto_sender):
            if (RELAY <= tick < RELAY+N and self.plan[0] == disable_new_write
                    and self.missing_slot is not None):
                return None
            # The actuator probe sees the material pair even if the port's read is erased.
            restore = self.written_at is not None and tick == self.written_at + 2*N
            actuator_input = None if restore and self.last_input is None else pair
            action = super().drive(tick, actuator_input, veto_sender)
            if action in ('relay_no', 'restore_relay'):
                p = self.plan[1]
                original = (self.baseline[p], self.baseline[(p+1) % N])
                assert pair == (original if action == 'relay_no' else original[::-1])
                self.edits.append(dict(tick=tick,action=action,pair=pair,raw=self.last_input,
                                       pair_read_available=actuator_input is not None))
            return action

    def instrument(*args, **kwargs):
        seam = Probe(*args, **kwargs)
        seam.revoked, seam.edits = [], []
        observed.append(seam)
        return seam

    result, physical = attempt(state, erasures=losses, station_type=instrument,
                               contact_tick=CONTACT, read_both=True, trace_site=15, check_native=native)
    ranks = {s.plan[0]: s for s in observed}
    probes = {site:ranks[station['rank']] for site,station in result['stations'].items()}
    return result, physical, probes


def summary(result):
    return dict(merging=[i for i,s in result['stations'].items() if s['commit']],
                vertices=result['length'],photons=result['photons'],residual_h=result['residual'],
                exact_hold=result['hold'],exact_contact=result['matches'])


def check_hold(start, physical, result):
    assert result['execution']==0 and result['hold'] and result['length']==N
    assert physical.ring==start.ring and physical.carriers==start.carriers
    assert result['photons']==[0,0] and result['residual']==0


def retry(physical, expected, native=False):
    result, actual, _ = trial(physical,native=native)
    assert result['execution']==5 and result['length']==19 and result['matches']
    assert result['photons']==[1,1] and result['residual']==0
    assert old.transport(actual).same(expected)
    return summary(result)


def native_actuator_control(state, events):
    # Independent pre-contact replay: omit only the writer's inverse operation.
    snapshots = []
    for break_restore in (False,True):
        nodes = state.ring
        operations = {tick:(i,action) for tick,i,action in events}
        assert len(operations)==len(events)
        for tick in range(CONTACT):
            if tick in operations:
                i,action = operations[tick]
                if not (break_restore and tick==744 and action=='restore_relay'):
                    j = (i+1)%N
                    (a,m),(b,n) = nodes[i],nodes[j]
                    changed = list(nodes)
                    changed[i],changed[j] = (a,(m&~1)|(n&1)),(b,(n&~1)|(m&1))
                    nodes = tuple(changed)
            nodes = R['transport'](nodes,2)
        assert [n for n,_ in nodes]==[n for n,_ in state.ring]
        snapshots.append([(i,m&1,n&1) for i,((_,m),(_,n)) in enumerate(zip(state.ring,nodes)) if m!=n])
    assert snapshots[0]==[] and [x[0] for x in snapshots[1]]==[0,1]
    return dict(working=snapshots[0],blocked_inverse=snapshots[1])


def masks(state, base, missing_echo):
    source, reader = 13, 0
    slot = base['stations'][source]['rank']
    ticks = [t for t,_,_ in base['stations'][reader]['replies'][slot]]
    counts = {}
    for failed in (False,True):
        outcomes = []
        for mask in range(16):
            erased = missing_echo | {t for j,t in enumerate(ticks) if mask & (1<<j)}
            loss = {reader:erased}
            if failed:
                loss[source] = set(base['stations'][source]['grant_times'])
            result, physical, probes = trial(state,loss)
            assert (probes[reader].missing_slot is not None) == (mask==15)
            if failed or mask==15:
                check_hold(state,physical,result)
            else:
                assert result['matches'] and result['execution']==5
            outcomes.append(result['execution'])
        counts['refusal' if failed else 'healthy'] = outcomes
    return dict(receipt_ticks=ticks,counts_by_mask=counts)


def main(profile):
    raw = WORDS[0]
    state = prepare(tuple(map(int,raw[20:]+raw[:20])),index=0,energy=6)
    expected,_ = forward(state)
    base,_,_ = trial(state,native=True)
    sites = base['stations']
    assert base['execution']==5 and base['matches']
    with FORECASTS.open() as f:
        rows = [row for row in csv.DictReader(f) if row['case']=='A']
    assert len(rows)==20 and {(int(r['source']),int(r['reader'])) for r in rows}=={
        (i,j) for i in sites for j in sites if i!=j}
    pairs, focus = [], {}
    for row in rows:
        source,reader = int(row['source']),int(row['reader'])
        target = (source,reader)==(13,0)
        if profile=='fast' and not target:
            continue
        slot = sites[source]['rank']
        first = int(row['arrival'])
        missing_echo = {first,first+1,first+N,first+N+1}
        start = START+slot*SLOT
        off = {reader:set(range(start,start+SLOT)) | missing_echo}
        grants = sites[source]['grant_times']
        assert len(grants)==2
        bad = {**off,source:set(grants)}
        if target:
            assert start==600 and first==720 and grants==[131,155]
        writers, retry_counts = [], []
        outcomes = {}
        for tag,loss in [('refusal',bad),('healthy',off)]:
            result,held,probes = trial(state,loss,native=target)
            check_hold(state,held,result)
            assert [i for i,s in probes.items() if s.missing_slot is not None]==[reader]
            assert [v for _,_,v in result['stations'][reader]['replies'][slot]]==['ERASURE']*4
            events = [e for e in result['events'] if e[0]>=RELAY]
            assert len(events)==2
            (u,w,write),(v,w2,restore) = events
            assert (w2,v,write,restore)==(w,u+2*N,'relay_no','restore_relay')
            if tag=='healthy':
                assert w==reader
            second = retry(held,expected,native=target)
            writers.append(w)
            retry_counts.append(len(second['merging']))
            if target:
                assert events==[(696,0,'relay_no'),(744,0,'restore_relay')]
                assert probes[reader].revoked==[(695,None)]
                assert probes[reader].edits[-1]['raw'] is None and not probes[reader].edits[-1]['pair_read_available']
                outcomes[tag] = dict(contact=summary(result),retry=second,edits=probes[reader].edits,
                    revoked={i:s.revoked for i,s in probes.items()},reads_15=result['raw_trace'][705:707],
                    missing_receipt=result['stations'][reader]['replies'][slot],
                    source_grants=result['stations'][source]['grant_times'])
                if tag=='healthy':
                    before = result['raw_trace']
                    actuator = native_actuator_control(state,result['events'])
                    extra, held_again,_ = trial(held,loss,native=True)
                    check_hold(held,held_again,extra)
                    repeated = retry(held_again,expected,native=True)
        cut,_,cut_probes = trial(state,off,disable_new_write=sites[reader]['rank'],native=target)
        assert set(summary(cut)['merging'])==set(sites)-{reader} and cut['length']==20
        assert cut_probes[reader].missing_slot==slot
        assert not [e for e in cut['events'] if e[0]>=RELAY]
        if target:
            differences = [i for i,(a,b) in enumerate(zip(before,cut['raw_trace'])) if a!=b]
            assert differences==[705,706,729,730]
            focus = dict(outcomes=outcomes,cut=summary(cut),cut_reads_15=cut['raw_trace'][705:707],
                         changed_at_15=differences,actuator=actuator,after_two_holds=repeated,
                         masks=masks(state,base,missing_echo))
        pairs.append(dict(source=source,reader=reader,writer_refusal_healthy=writers,
                          retry_merges=retry_counts,cut_merges=cut['execution']))
    count = 1 if profile=='fast' else 20
    checks = dict(placements=len(pairs)==count, recovered_contacts=sum(sum(x['retry_merges']) for x in pairs)==10*count,
                  write_cut_four=all(x['cut_merges']==4 for x in pairs), arrival_705=focus['changed_at_15'][0]==705,
                  inverse_while_input_erased=len(focus['actuator']['blocked_inverse'])==2,
                  receipt_masks=len(focus['masks']['counts_by_mask']['healthy'])==16,
                  after_two_holds=focus['after_two_holds']['exact_contact'])
    return dict(profile=profile,assertions=checks,placements=len(pairs),contact_tick=CONTACT,
                example_A=focus,pairs=pairs,dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    result=main(p.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
