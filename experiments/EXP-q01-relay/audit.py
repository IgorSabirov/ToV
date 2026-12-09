"""Direct named-Q test of the forecast 718 -> 720 for preparation A."""
import argparse
import json
from pathlib import Path
import platform
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-confirm'))
from confirm import N, Receiver, R, attempt, four, local_contact, old
from exchange import WORDS, forward, prepare

WITNESS, READER, ABSENT = 2, 0, 13
TARGET_SLOT = 4
RELAY_START, CONTACT = 696, 768


def simulate(start, *, refusal, disable_write=False, lost_relay=(), wait_laps=0):
    nodes = start.ring
    stations = {}
    for i, (name, m) in enumerate(nodes):
        if m == 2 and nodes[i-1][1] == 1:
            e = start.carriers[name][0]
            stations[i] = Receiver(True, e == 6, e, read_both=True)
    source, reader = stations[WITNESS], stations[READER]
    initial_cost = N + four([m & 1 for _, m in nodes])
    receiver_trace, relay_reads, edits, path = [], [], [], []
    heard_no = False
    written = None
    for tick in range(CONTACT):
        for i, station in stations.items():
            erased = ((i == READER and (600 <= tick < 696 or tick in lost_relay)) or
                      (refusal and i == ABSENT and tick in (131,155)))
            local = None if erased else nodes[i][1] & 1
            station.learn(tick,local)
            if i == WITNESS and source.replies[TARGET_SLOT]:
                latest, _, verdict = source.replies[TARGET_SLOT][-1]
                if latest == tick and verdict == 'NO':
                    heard_no = True
            if i == READER:
                receiver_trace.append(local)
                if tick >= RELAY_START:
                    phase = tick % N
                    if phase in (reader.plan[1], (reader.plan[1]+1) % N):
                        unchanged = reader.baseline[phase]
                        was_granted = reader.granted
                        if local is not None and local != unchanged:
                            reader.granted = False
                        relay_reads.append([tick, local, unchanged, was_granted, reader.granted])
        actions = []
        if N <= tick < RELAY_START:
            for i,s in stations.items():
                pair = (nodes[i][1] & 1, nodes[(i+1)%N][1] & 1)
                action = s.drive(tick,pair,False)
                if action:
                    actions.append((i,action))
        if tick >= RELAY_START and tick % N == source.plan[1]:
            if written is None and tick >= RELAY_START + wait_laps*N and heard_no and not disable_write:
                written = tick
                actions.append((WITNESS,'relay_no'))
            elif written is not None and tick == written+N:
                actions.append((WITNESS,'restore_relay'))
        assert len(actions) <= 1
        for i, action in actions:
            j = (i+1)%N
            (u, m), (v, n) = nodes[i], nodes[j]
            assert (m&1) != (n&1)
            if action in ('relay_no','restore_relay'):
                original = [source.baseline[tick%N],source.baseline[(tick+1)%N]]
                assert [m&1,n&1] == (original if action=='relay_no' else original[::-1])
                edits.append(dict(t=tick, operation=action, sites=[i,j], names=[u,v],
                                  before=[m&1,n&1], after=[n&1,m&1]))
            changed=list(nodes)
            changed[i],changed[j]=(u,(m&2)|(n&1)),(v,(n&2)|(m&1))
            nodes=tuple(changed)
        if tick in (718,719,720):
            path.append(dict(t=tick, sites=[0,1,2,3], bits=[m&1 for _,m in nodes[:4]],
                             names=[u for u,_ in nodes[:4]]))
        masks = [m for _,m in nodes]
        assert max(masks)<=3 and sum(m&1 for m in masks)==12 and sum(bool(m&2) for m in masks)==12
        assert len(nodes)+four([m&1 for m in masks])==initial_cost
        nodes=R['transport'](nodes,2)
    assert nodes == start.ring
    merged, recoil = local_contact(nodes,start.carriers,stations)
    graph = len(merged) + four([m&1 for _,m in merged])
    residual = graph - sum(e for e,_ in recoil.values())
    photons = [sum(bool(m&bit) for _,m in merged) for bit in (4,8)]
    final = R['transport'](merged,2)
    full_contact = exact_hold = False
    totals = None
    if residual == 0:
        actual = old.State(merged,recoil)
        settled = old.transport(actual)
        expected, _ = forward(start)
        exact_hold, full_contact = actual.same(start), settled.same(expected)
        totals = list(settled.totals())
        assert settled.ring == final and totals == list(start.totals())
    return dict(receipts_at_2=source.replies[TARGET_SLOT], origin_grant_13=stations[ABSENT].grants_heard,
                relay_writes=edits, relay_reads_0=relay_reads, path_after_local_write=path,
                final_local_grants={i:s.granted for i,s in stations.items()}, vertices=len(final),
                photons=photons, totals=totals, residual=residual,
                exact_hold=exact_hold, exact_contact=full_contact), receiver_trace


def main(profile):
    raw=WORDS[0]
    word=tuple(map(int,raw[20:]+raw[:20]))
    start=prepare(word,index=0,energy=6)
    settings=dict(refused=dict(refusal=True), control=dict(refusal=False),
                  write_off=dict(refusal=True,disable_write=True),
                  first_read_lost=dict(refusal=True,lost_relay=(720,)),
                  relay_unread=dict(refusal=True,lost_relay=(720,721)),
                  one_lap_later=dict(refusal=True,wait_laps=1))
    runs, traces = {}, {}
    for key, opts in settings.items():
        runs[key], traces[key] = simulate(start, **opts)
        assert traces[key][600:696] == [None]*96
    refused, control = runs['refused'], runs['control']
    for key, refused_grant in [('refused',True),('control',False)]:
        erasures={READER:set(range(600,696))}
        if refused_grant:
            erasures[ABSENT]={131,155}
        raw_run,_=attempt(start,read_both=True,erasures=erasures,trace_site=READER)
        assert traces[key][:720] == raw_run['raw_trace']
    diff = [i for i,(a,b) in enumerate(zip(traces['refused'],traces['control'])) if a!=b]
    late = [i for i,(a,b) in enumerate(zip(traces['one_lap_later'],traces['control'])) if a!=b]
    path_diff = [[j for j,(a,b) in enumerate(zip(x['bits'],y['bits'])) if a!=b]
                 for x,y in zip(refused['path_after_local_write'],control['path_after_local_write'])]
    checks = dict(
        trigger=[(t,v) for t,bit,v in refused['receipts_at_2']] ==
                [(646,'NO'),(647,'NO'),(670,'NO'),(671,'NO')] and
                all(v=='YES' for t,bit,v in control['receipts_at_2']),
        forecast=(diff==[720,721] and traces['refused'][720]==1 and traces['control'][720]==0),
        transport=(path_diff==[[2,3],[1,2],[0,1]]),
        write_and_restore=([x['t'] for x in refused['relay_writes']]==[718,742] and not control['relay_writes']),
        named_outcomes=(refused['exact_hold'] and control['exact_contact'] and control['photons']==[1,1]
                        and not any(refused['final_local_grants'].values()) and all(control['final_local_grants'].values())),
        cut_write=(traces['write_off']==traces['control'] and runs['write_off']['vertices']==23 and
                   not runs['write_off']['relay_writes']),
        cut_read=(runs['first_read_lost']['exact_hold'] and runs['relay_unread']['vertices']==23
                  and runs['relay_unread']['residual']==1),
        late_write=(late==[744,745] and [x['t'] for x in runs['one_lap_later']['relay_writes']]==[742,766]
                    and runs['one_lap_later']['exact_hold']))
    report=dict(profile=profile,assertions=checks,contact_after_Q=CONTACT,changed_readings=diff,
                changed_path_sites=path_diff,readings_0_at_720={k:trace[720] for k,trace in traces.items()},
                runs=runs,dependencies={'python':platform.python_version()})
    print(json.dumps(report,indent=2,ensure_ascii=False))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),default='deep')
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
