"""Trace hypothesis records, the local choice, physical writes and the named deadline."""
import argparse
from pathlib import Path
import json
import platform
from runpy import run_path

from choice import ReturnListener
from witness import CONTACT

previous = run_path(str(Path(__file__).resolve().parents[1] / 'EXP-q01-offer-erasure/check.py'))
simulate = previous['simulate']
fingerprint = previous['fingerprint']
OFFER_ERASURES = {849,850,873,874}


def evidence(pending):
    return {o:{key:[o+t for t in values] for key,values in record.items()}
            for o,record in pending.items()}


def trial(late,failed,extra=(),*,expect_choice=True):
    origin = 864 if late else 816
    end = origin+CONTACT
    selected = origin+202
    slot = origin+225
    snapshots={}
    calibration={}
    final={}
    initial=None
    detector_ticks=(897,898,1017,1018,1041,1042,1065,1066)

    def probe(t,state,seams,due):
        nonlocal initial
        if t==0:
            initial=state
        s=seams[15]
        if t in (201,202):
            calibration[t]=dict(mark=s.current_mark,measured_delay=s.return_latency)
        if t in detector_ticks or t==slot:
            snapshots[t]=dict(origin=s.origin,candidates=s.last_choices,records=evidence(s.pending),
                              previous_pair=s.previous_mark,current_pair=s.current_mark,
                              offered=s.offered,armed=s.armed,granted=s.granted,
                              offers=[] if s.origin is None else [s.origin+x for x in s.reads['offer']],
                              grants=[] if s.origin is None else [s.origin+x for x in s.grants_heard])
        if t==end:
            final.update(due=list(due),vertices_before_action=len(state.ring),
                         equal_named_ring=state.ring==initial.ring,
                         equal_carriers=state.carriers==initial.carriers,
                         photons_before_action=[sum(bool(m&b) for _,m in state.ring) for b in (4,8)],
                         totals_before_action=state.totals(),
                         seam_decisions={i:bool(node.contact_due() and node.granted) for i,node in seams.items()})

    r,bits,history=simulate(ReturnListener,OFFER_ERASURES|set(extra),late,failed,end,probe=probe)
    assert calibration[201]['measured_delay'] is None and calibration[202]['measured_delay']==202
    assert snapshots[898]['candidates']==(816,864) and snapshots[898]['origin'] is None
    assert snapshots[898]['records'][816]['offers']==[897] and snapshots[898]['records'][864]['offers']==[]
    target=[(t,o) for t,i,o in r['starts'] if i==15]
    if expect_choice:
        assert target==[(selected,origin)] and snapshots[selected]['origin']==origin
        assert bits[selected-1:selected+1]==[0,1] and bits[selected-25:selected-23]==[1,0]
        assert snapshots[selected]['previous_pair']==(selected-24,'swapped')
        assert snapshots[selected]['current_pair']==(selected,'clean')
        assert snapshots[selected]['records']=={}
    else:
        assert not target
    assert r['true_origin']==origin
    assert not [e for e in r['new_receipt_writes'] if e[1]==15 and e[0]<selected]
    assert final['equal_named_ring'] and final['equal_carriers'] and final['totals_before_action']==(28,0)
    assert final['photons_before_action']==[0,0]
    positive=expect_choice and not ({origin+129,origin+153}<=set(extra))
    writes=[(t,i) for t,i,a in r['new_receipt_writes']]
    if positive:
        assert snapshots[selected]['armed'] and snapshots[selected]['granted']
        assert (slot,15) in writes and len(writes)==5
        c=r['contact']
        assert c['t']==end and c['vertices']==19 and c['photons']==[1,1] and c['named_match']
        assert c['totals']==(28,0) and final['due']==[0,2,10,13,15]
        assert c['grants_15']==[t for t in (origin+129,origin+153) if t not in extra]
    else:
        assert not final['due'] and not any(final['seam_decisions'].values()) and r['contact'] is None
        assert {i for _,i in writes}=={0,2,10,13} and len(writes)==4
    return dict(payer_origin=origin,source13_failed=failed,additional_erasures=sorted(extra),
                latency=calibration,choices=target,margin=slot-selected if expect_choice else None,
                at_15={t:bits[t:t+2] for t in (897,1017,1041,1065)},
                snapshots=snapshots,receipt_writes=writes,deadline=end,at_deadline=final,
                contact=r['contact']),history


def audit(profile):
    results={}
    for failed in ((False,) if profile=='fast' else (False,True)):
        early,a=trial(False,failed)
        late,b=trial(True,failed)
        assert a[:1017]==b[:1017] and a[1017]!=b[1017]
        assert early['snapshots'][1017]['records'][816]==dict(offers=[897],grants=[945,969])
        assert late['snapshots'][1065]['records'][864]==dict(offers=[921,945],grants=[993,1017])
        cut,_=trial(False,failed,(945,969))
        assert cut['snapshots'][1017]['records'][816]==dict(offers=[897],grants=[])
        assert cut['snapshots'][1017]['records'][864]['grants']==[993]
        assert not cut['snapshots'][1018]['armed'] and cut['choices']==early['choices']
        controls={}
        if profile=='deep':
            for late_flag,tag,lost,choice in [
                (False,'only_945_erased',(945,),True),(False,'only_969_erased',(969,),True),
                (True,'late_grants_erased',(993,1017),True),
                (False,'early_return_erased',(1017,1018),False),
                (True,'late_return_erased',(1065,1066),False)]:
                control,_=trial(late_flag,failed,lost,expect_choice=choice)
                observed=control['payer_origin']+202
                control['snapshots']={t:control['snapshots'][t] for t in (observed-1,observed)}
                controls[tag]=control
        results['refusal13' if failed else 'grant13']=dict(
            early=early,late=late,early_grants_erased=cut,controls=controls,
            identical_records_through=1016,first_local_difference=1017,
            prefix_hashes=[fingerprint(records[:1017]) for records in (a,b)])
    return dict(profile=profile,assertions=dict(
        calibrated_both_origins=all(r['early']['choices']==[(1018,816)] and r['late']['choices']==[(1066,864)]
                                    for r in results.values()),
        both_margins_23=all(r['early']['margin']==r['late']['margin']==23 for r in results.values()),
        named_contacts=all(r[k]['contact']['named_match'] for r in results.values() for k in ('early','late')),
        no_contact_without_grants=all(r['early_grants_erased']['at_deadline']['due']==[] for r in results.values()),
        matched_prefix=all(r['prefix_hashes'][0]==r['prefix_hashes'][1] for r in results.values()),
        controls=all(len(r['controls'])==(5 if profile=='deep' else 0) for r in results.values())),
        results=results,dependencies={'python':platform.python_version()})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),default='deep')
    result=audit(p.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
