"""Continuous named Q dynamics with read-only probes and individual actuator cuts."""
import argparse
from types import SimpleNamespace
import json
import platform

from restart import N, CONTACT, RestartSeam
from confirm import local_contact, old
from exchange import WORDS, forward, prepare

HORIZON = 1728
PROBE_TICKS = (753,754,768,769)


def swap(state, site):
    nodes = list(state.ring)
    j = (site+1) % N
    (a,m),(b,n) = nodes[site],nodes[j]
    assert (m^n)&1
    nodes[site],nodes[j] = (a,(m&~1)|(n&1)), (b,(n&~1)|(m&1))
    return old.State(tuple(nodes),state.carriers)


def dirty(seam):
    return dict(armed=seam.armed,granted=seam.granted,offered=seam.offered,sent=seam.sent,
                receipts=sum(map(len,seam.replies)),grants=len(seam.grants_heard),
                offers=len(seam.reads['offer']),missing=seam.missing_slot,own_write=seam.written_at,
                heard_no=seam.heard_foreign_no)


def confirmations(seam, tick):
    origin = seam.origin
    receipts = [[(origin+t, val) for t,_,val in slot] for slot in seam.replies]
    assert origin is not None and len(receipts)==5
    assert all(len(row)==4 and all(origin<t<tick and val=='YES' for t,val in row) for row in receipts)
    grants = [origin+t for t in seam.grants_heard]
    offers = [origin+t for t in seam.reads['offer']]
    assert len(grants)==len(offers)==2
    return dict(origin=origin,offers=offers,grants=grants,
                receipt_times=[[t for t,_ in row] for row in receipts])


def simulate(*, failed=False, fault='none', delay=0, ordinary=False):
    raw = WORDS[0]
    start = prepare(tuple(map(int,raw[20:]+raw[:20])),index=0,energy=6)
    oracle, _ = forward(start)
    state = start
    seams = {}
    for i,(name,m) in enumerate(state.ring):
        if m==2 and state.ring[i-1][1]==1:
            energy = state.carriers[name][0]
            seams[i] = RestartSeam(energy==6,energy)
    original_seams = seams.copy()
    erased = {} if ordinary else {0:set(range(600,696)) | {720,721,744,745}}
    if failed:
        erased[13] = {131,155}
    events, edits, commands, contacts = [], [], [], []
    probes = {0:{},15:{}}
    first_due = None
    queued = None
    late_states = []
    receipts = {}
    physical_contact = None
    stopped = HORIZON
    for tick in range(HORIZON+1):
        assert state.totals()==start.totals()
        assert not any(m & 12 for _,m in state.ring)
        if tick==CONTACT:
            first_due = dict(equal=state.ring==start.ring and state.carriers==start.carriers)
        if tick>=HORIZON-2*N and tick%(2*N)==0:
            late_states.append((state.ring,state.carriers))
        for i,s in seams.items():
            bit = None if tick in erased.get(i,()) else state.ring[i][1]&1
            if i in probes and tick in PROBE_TICKS:
                probes[i][tick] = bit
            # At a clear event verify the old registers existed and became empty in place.
            old_registers = dirty(s) if s.wait_seen and s.origin is not None else None
            event = s.observe(bit)
            assert s.clock==tick
            if event:
                row = dict(t=tick,site=i,event=event,origin=s.origin)
                if event=='clear':
                    row['before'] = old_registers
                    assert old_registers['receipts']==20
                    assert not any(x for x in dirty(s).values())
                    assert s.first is None and not s.wait_seen and not s.tail
                    assert not any((*s.reads.values(),*s.sightings.values()))
                events.append(row)
        due = [i for i,s in seams.items() if s.contact_due() and s.granted]
        if tick==CONTACT:
            first_due['old_commits'] = due
        if due:
            contacts.append((tick,due))
            gates = {i:SimpleNamespace(granted=s.contact_due() and s.granted,q=s.q,is_payer=s.is_payer) for i,s in seams.items()}
            nodes,carriers = local_contact(state.ring,state.carriers,gates)
            acted = old.State(nodes,carriers)
            actual = old.transport(acted)
            assert len(due)==5 and actual.same(oracle) and actual.totals()==start.totals()
            assert state.ring==start.ring and state.carriers==start.carriers
            photons = [sum(bool(m&b) for _,m in nodes) for b in (4,8)]
            assert photons==[1,1] and len(nodes)==19
            physical_contact = dict(tick=tick,vertices=len(nodes),photons=photons,
                                    conserved_totals=actual.totals(),named_match=actual.same(oracle))
            receipts={i:confirmations(seams[i],tick) for i in due}
            stopped = tick
            break
        actions = []
        for i,s in seams.items():
            pair = state.ring[i][1]&1, state.ring[(i+1)%N][1]&1
            if tick in erased.get(i,()) and s.written_at is not None and s.origin is not None and tick-s.origin==s.written_at+2*N:
                pair = None
            action = s.command(pair)
            if not action:
                continue
            commands.append((tick,i,action))
            if action=='restore_relay' and tick==744:
                if fault=='blocked':
                    continue
                if delay:
                    queued = (tick+delay,i,action)
                    continue
            if action=='send' and s.closed_due is not None and fault=='no_offer':
                continue
            actions.append((tick,i,action))
        if queued is not None and queued[0]==tick:
            actions.append(queued)
            queued = None
        assert len(actions)<=1
        for _,i,action in actions:
            state = swap(state,i)
            edits.append((tick,i,action))
        if tick < HORIZON:
            state = old.transport(state)
    return dict(same_objects=all(s is original_seams[i] for i,s in seams.items()),
                events=events, commands=commands,edits=edits,contacts=contacts,first_due=first_due,
                read_15=[probes[15][t] for t in (753,754)],read_0=[probes[0].get(t) for t in (768,769)],
                offer_delays={i:s.offer_latency for i,s in seams.items() if not s.is_payer},
                same_last_named_slices=len(late_states)==2 and late_states[0]==late_states[1],
                stopped=stopped,receipts=receipts,physical_contact=physical_contact,
                last_vertices=len(state.ring) if physical_contact is None else physical_contact['vertices'])


def verify(result, fault, delay=0):
    by_kind = {k:[x for x in result['events'] if x['event']==k] for k in ('clear','payer_start','offer_start')}
    origin = 816+delay
    assert (744,0,'restore_relay') in result['commands']
    assert result['first_due']['old_commits']==[]
    assert result['offer_delays']=={2:47,10:39,13:36,15:34}
    if fault=='blocked':
        assert not any(by_kind.values()) and not result['contacts']
        assert result['edits'][-1]==(696,0,'relay_no') and result['read_0']==result['read_15']==[1,0]
        assert not result['first_due']['equal'] and result['same_last_named_slices']
        return
    assert (744+delay,0,'restore_relay') in result['edits']
    assert result['first_due']['equal']==(delay==0)
    assert result['read_15']==result['read_0']==([1,0] if delay else [0,1])
    clears={x['site']:x['t'] for x in by_kind['clear']}
    assert len(by_kind['clear'])==5 and clears=={i:t+delay for i,t in {0:769,2:767,10:759,13:756,15:754}.items()}
    assert [(x['site'],x['t'],x['origin']) for x in by_kind['payer_start']]==[(0,origin,origin)]
    assert (origin+N,0,'send') in result['commands']
    if fault=='no_offer':
        assert not result['contacts'] and not by_kind['offer_start'] and result['same_last_named_slices']
        assert not [e for e in result['edits'] if e[0]>=origin]
        return
    assert (origin+N,0,'send') in result['edits']
    assert len(by_kind['offer_start'])==4
    assert {x['site']:(x['t'],x['origin']) for x in by_kind['offer_start']}=={
        i:(origin+d,origin) for i,d in result['offer_delays'].items()}
    assert result['contacts']==[(origin+CONTACT,[0,2,10,13,15])]
    physical_receipts = [(t,i) for t,i,a in result['edits'] if t>origin and a=='write_yes']
    assert len(physical_receipts)==5 and len({i for _,i in physical_receipts})==5
    assert all(v['origin']==origin for v in result['receipts'].values())


def main(profile):
    runs={}
    ordinary=simulate(ordinary=True)
    assert ordinary['contacts']==[(768,[0,2,10,13,15])] and not ordinary['events']
    for failed,name in ((False,'grant13'),(True,'refusal13')):
        settings=[('normal','none',0),('blocked','blocked',0),('offer_cut','no_offer',0)]
        if profile=='deep':
            settings.extend((('delay48','none',48),('delay96','none',96)))
        for tag,fault,delay in settings:
            r=simulate(failed=failed,fault=fault,delay=delay)
            verify(r,fault,delay)
            runs[name+'_'+tag]=r
    return dict(profile=profile,assertions=dict(
        ordinary_A=ordinary['first_due']['equal'], both_predicted_reads=all(
            runs[k+'_normal']['read_0']==runs[k+'_normal']['read_15']==[0,1] for k in ('grant13','refusal13')),
        same_five_controllers=all(r['same_objects'] for r in runs.values()), five_fresh_positive_slots=all(len(r['receipts'])==5 for r in runs.values() if r['contacts']),
        required_controls=len(runs)==(6 if profile=='fast' else 10), no_starts_on_blocked=all(
            not runs[k+'_blocked']['events'] for k in ('grant13','refusal13'))),
        ordinary_contact=ordinary['contacts'], horizon=HORIZON,runs=runs,dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    r=main(p.parse_args().profile)
    print(json.dumps(r,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(r['assertions'].values()) else 1)
