"""Compare real local input histories through a one- and a two-passage blackout."""
import argparse
from hashlib import sha256
import json
import platform
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

from listener import N, OfferListener, RestartSeam
from confirm import local_contact, old
from exchange import WORDS, forward, prepare

swap = run_path(str(Path(__file__).resolve().parents[1] / 'EXP-q01-material-restart/audit.py'))['swap']

WINDOWS = ((849,850),(873,874),(897,898))
BASE_LOSS = set(range(600,696)) | {720,721,744,745}
LATE_PAYER = {768,769,792,793}


def local_bytes(record):
    return json.dumps(record,sort_keys=True,separators=(',',':'),default=list).encode()


def fingerprint(records):
    return sha256(b'\n'.join(records)).hexdigest()


def simulate(controller, missed, late, failed, until, *, probe=None):
    raw = WORDS[0]
    state = prepare(tuple(map(int,raw[20:]+raw[:20])),index=0,energy=6)
    start = state
    oracle,_ = forward(start)
    seams = {i:controller(state.carriers[n][0]==6,state.carriers[n][0])
             for i,(n,m) in enumerate(state.ring) if m==2 and state.ring[i-1][1]==1}
    lost = {0:BASE_LOSS | (LATE_PAYER if late else set()),15:set(missed),13:{131,155} if failed else set()}
    history, bits, edits, starts = [],[],[],[]
    candidates, contact = {},None
    for tick in range(until+1):
        assert state.totals()==start.totals() and all(m<4 for _,m in state.ring)
        local_bit = local_event = local_command = actuator = None
        for i,s in seams.items():
            bit = None if tick in lost.get(i,()) else state.ring[i][1]&1
            event = s.observe(bit)
            assert s.clock==tick
            if event in ('offer_start','payer_start'):
                starts.append((tick,i,s.origin))
            if i==15:
                local_bit,local_event = bit,event
                bits.append(bit)
                if tick in (850,874,898):
                    candidates[tick] = dict(origin=s.origin, direct=tick-s.offer_latency,
                                            choices=list(getattr(s,'last_choices',())))
        due = [i for i,s in seams.items() if s.contact_due() and s.granted]
        if probe is not None:
            probe(tick,state,seams,due)
        if due:
            gates={i:SimpleNamespace(granted=s.contact_due() and s.granted,q=s.q,is_payer=s.is_payer)
                   for i,s in seams.items()}
            nodes,carriers=local_contact(state.ring,state.carriers,gates)
            actual=old.transport(old.State(nodes,carriers))
            assert due==[0,2,10,13,15] and actual.same(oracle) and actual.totals()==start.totals()
            assert state.ring==start.ring and state.carriers==start.carriers
            assert all(len(s.replies)==5 and all(len(row)==4 and all(v=='YES' for _,_,v in row)
                       for row in s.replies) for s in seams.values())
            contact=dict(t=tick,merging=due,vertices=len(nodes),
                         photons=[sum(bool(m&b) for _,m in nodes) for b in (4,8)],
                         named_match=actual.same(oracle),totals=actual.totals(),
                         offers_15=[seams[15].origin+t for t in seams[15].reads['offer']],
                         grants_15=[seams[15].origin+t for t in seams[15].grants_heard])
            break
        actions=[]
        for i,s in seams.items():
            # A receiver awaiting the physical offer samples only its own port.
            pair=None
            if s.origin is not None and tick-s.origin>=N:
                pair=state.ring[i][1]&1,state.ring[(i+1)%N][1]&1
                if tick in lost.get(i,()) and s.written_at is not None and tick-s.origin==s.written_at+2*N:
                    pair=None
            action=s.command(pair)
            if i==15:
                actuator,local_command=pair,action
            if action:
                actions.append((tick,i,action))
        assert len(actions)<=1
        name=state.ring[15][0]
        history.append(local_bytes((tick,local_bit,name,state.ring[15][1]&2,state.carriers[name],
                                    local_event,actuator,local_command,vars(seams[15]))))
        for _,i,action in actions:
            state=swap(state,i)
            edits.append((tick,i,action))
        if tick<until:
            state=old.transport(state)
    payer_start,=[t for t,i,o in starts if i==0]
    truth=864 if late else 816
    assert payer_start==truth and (truth+N,0,'send') in edits
    assert (744,0,'restore_relay') in edits and seams[15].offer_latency==34
    if contact is not None:
        assert contact['vertices']==19 and contact['photons']==[1,1]
        assert len({i for t,i,a in edits if t>truth and a=='write_yes'})==5
        assert {o for t,i,o in starts}=={truth}
    write,=[t for t,i,a in edits if i==0 and a=='send' and t>768]
    report=dict(last_tick=tick,true_origin=payer_start,new_offer_write=write,received={v:[bits[t] for t in window] for v,window in
                    zip(('first','second','third'),WINDOWS)},starts=starts,choices_15=candidates,
                new_receipt_writes=[e for e in edits if e[0]>truth and e[2]=='write_yes'],
                payer_restores=[t for t,i,a in edits if i==0 and t>truth and a=='restore'],
                contact=contact)
    return report,bits,history


def compare(early, late):
    a,abits,alocal=early
    b,bbits,blocal=late
    stop=899
    assert a['true_origin']==816 and b['true_origin']==864
    assert a['choices_15'][898]['choices']==b['choices_15'][898]['choices']==[816,864]
    assert a['choices_15'][898]['origin'] is None and b['choices_15'][898]['origin'] is None
    assert abits[:stop]==bbits[:stop] and alocal[:stop]==blocal[:stop]
    assert len(alocal)==len(blocal) and len(alocal)>=stop
    bit_diff=[i for i,(x,y) in enumerate(zip(abits,bbits)) if x!=y]
    local_diff=[i for i,(x,y) in enumerate(zip(alocal,blocal)) if x!=y]
    assert bit_diff and bit_diff[0]==local_diff[0]
    first=bit_diff[0]
    assert first>898 and abits[897:899]==bbits[897:899]==[1,0]
    assert abits[849:851]==abits[873:875]==[None,None]
    return dict(prefix_ticks=[0,898],equal_raw_samples=stop,equal_full_local_records=stop,
                local_prefix_sha256=[fingerprint(side[:stop]) for side in (alocal,blocal)],
                raw_prefix=''.join('.' if x is None else str(x) for x in abits[:stop]),
                first_later_bit_difference=first,first_later_local_difference=local_diff[0],
                first_later_pairs=[abits[first:first+2],bbits[first:first+2]],
                all_later_raw_differences=bit_diff,early=a,late=b)


def run(profile):
    runs={}
    for failed in ((False,) if profile=='fast' else (False,True)):
        branch='refusal13' if failed else 'grant13'
        one=set(WINDOWS[0])
        two=one | set(WINDOWS[1])
        legacy,_,_=simulate(RestartSeam,one,False,failed,898)
        assert legacy['choices_15'][874]['origin'] is None and legacy['choices_15'][874]['direct']==840
        assert (898,15,864) in legacy['starts']
        fixed,_,_=simulate(OfferListener,one,False,failed,1584)
        assert fixed['choices_15'][874]['choices']==[816] and (874,15,816) in fixed['starts']
        assert fixed['contact']['t']==1584
        early=simulate(OfferListener,two,False,failed,1070)
        late=simulate(OfferListener,two,True,failed,1070)
        controls={}
        for tag,erase,slow,want in [('intact',set(),False,850),('late_first_erased',one,True,898),
                                   ('first_bit',{849},False,874),('second_bit',{850},False,874)]:
            x,_,_=simulate(OfferListener,erase,slow,failed,1632)
            assert (want,15,x['true_origin']) in x['starts'] and x['contact']['t']==x['true_origin']+768
            controls[tag]=x
        _,early_b,_=simulate(OfferListener,set(),False,failed,898)
        _,late_b,_=simulate(OfferListener,set(),True,failed,898)
        unclipped=[t for t,(x,y) in enumerate(zip(early_b,late_b)) if x!=y]
        assert unclipped==[849,850,873,874]
        runs[branch]=dict(legacy_one=legacy,fixed_one=fixed,two=compare(early,late),
                          controls=controls,unmasked_local_raw_differences=unclipped)
    return dict(profile=profile,runs=runs,assertions=dict(
        false_start_observed=all((898,15,864) in r['legacy_one']['starts'] for r in runs.values()),
        recovered_on_second=all(r['fixed_one']['contact']['named_match'] for r in runs.values()),
        matched_prefixes=all(r['two']['equal_full_local_records']==899 for r in runs.values()),
        actual_writes_and_contacts=all(r['fixed_one']['contact']['photons']==[1,1] and
             len(r['fixed_one']['new_receipt_writes'])==5 for r in runs.values()),
        both_payer_origins=all(r['two']['early']['true_origin']!=r['two']['late']['true_origin'] for r in runs.values()),
        mask_controls=all(len(r['controls'])==4 for r in runs.values())),
        dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    result=run(p.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
