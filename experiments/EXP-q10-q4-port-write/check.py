"""Read a neighbouring-port exchange at the original left material carrier."""
import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
import runpy
import sys

import numpy
import scipy

EXPERIMENTS = Path(__file__).resolve().parents[1]
PARENT = EXPERIMENTS / 'EXP-q10-veto-arrival'
sys.path.insert(0, str(PARENT))
prior = runpy.run_path(str(PARENT / 'check.py'))
from native import ROOTS, history_from, native, prep
from ordered import ordered_step
from arrival import owners_at_I, owners_at_Q
from journal import Journal

ARCHIVE = EXPERIMENTS.parent / 'results/RUN-20261130-5c9af103c211/trace.json.xz'
MODES = ('off', 'conditional', 'always')
Q4 = 9


def archive_names(archive, journal):
    names = []
    for index, node in enumerate(archive['names']):
        name = tuple(node) if node[0]=='atom' else (node[0], *(names[k] for k in node[1:]))
        if journal.ref(name) != index:
            raise ValueError('The archived name table is inconsistent')
        names.append(name)


def apply_write(state, reader, mode):
    """One evaluation on the addressed edge. Only the local register controls the swap."""
    cycle = list(state.ring)
    at = next(i for i,(n,_) in enumerate(cycle) if n==reader)
    prev = (at-1) % len(cycle)
    left,a = cycle[prev]
    right,b = cycle[at]
    e,j = state.carriers[reader]
    exchange = mode=='always' or (mode=='conditional' and (e-j)%2==0)
    if exchange:
        cycle[prev] = (left, (a & ~4) | (b & 4))
        cycle[at] = (right, (b & ~4) | (a & 4))
    return native.State(tuple(cycle), state.carriers.copy()), left, exchange


def audit_write(state, result, reader, predecessor, mode):
    restored,_,_ = apply_write(result,reader,mode)
    if not (restored.same(state) and result.totals()==state.totals()
            and result.carriers==state.carriers):
        raise ValueError('Failed involution or conservation on the writer edge')
    for (n,w),(m,v) in zip(state.ring,result.ring,strict=True):
        permitted = 4 if n in (reader,predecessor) else 0
        if n!=m or (v^w) & ~permitted:
            raise ValueError('A non-addressed site, bit or name changed')


def at_port(row, side):
    return dict(row['ring'])[row['owners'][side]]


def simulate(start, order, mode, last_t, journal):
    state = start
    ports = {'R':(ROOTS['R'],2), 'a':(('atom',2),1), 'L':(ROOTS['L'],2)}
    entry_totals = state.totals()
    rows, logs = [], []
    trigger = None
    for t in range(last_t+1):
        sides = {s:ports[s][0] for s in ('L','R')}
        middle,final,gates = ordered_step(state,sides,order,t==0)
        logs.append(gates)
        for h,output,follow in [(2*t,middle,owners_at_I),(2*t+1,final,owners_at_Q)]:
            movement = follow(state,output)
            ports = {s:movement[p] for s,p in ports.items()}
            reader = ports['a'][0]
            if h%2 and trigger is None and reader in output.carriers:
                before = output
                output,pred,exchange = apply_write(before,reader,mode)
                audit_write(before,output,reader,pred,mode)
                e,j = before.carriers[reader]
                trigger = dict(h=h,reader=journal.ref(reader),predecessor=journal.ref(pred),
                               input_register=(e,j),parity=(e-j)%2,exchange=exchange,
                               sender_present=(ports['R'][0]==reader),
                               totals_before=before.totals(),totals_after=output.totals(),
                               before=prior['record'](journal,before,ports,h))
            if output.totals()!=entry_totals:
                raise ValueError('Total energy or momentum changed after launch')
            rows.append(prior['record'](journal,output,ports,h))
            state=output
    natural_gate = next(g['eligible'] for block in logs[0] for g in block['gates'] if g['side']=='R')
    return dict(rows=rows,gates=logs,trigger=trigger,natural_gate=natural_gate)


def geometry(row):
    return [(name,word&3) for name,word in row['ring']]


def first_change(rows, baseline, read):
    return next((x['h'] for x,y in zip(rows,baseline,strict=True) if read(x)!=read(y)),None)


def incoming_a(rows, h):
    # Q moves the a bits of the successor onto the new owner of b1(L).
    ring = rows[h-1]['ring']
    i = next(i for i,(n,_) in enumerate(ring) if n==rows[h-1]['owners']['L'])
    node,word = ring[(i+1)%len(ring)]
    if word&5 != at_port(rows[h],'L')&5:
        raise ValueError('Incoming a bits do not reproduce the local Q read')
    return dict(node=node,word=word,bit=int(bool(word&4)))


def measure(run, baseline):
    rows,trigger=run['rows'],run['trigger']
    q4=rows[Q4]
    first=next((r for r in rows if trigger and r['h']>trigger['h']
                and r['owners']['a']==r['owners']['L']),None)
    read=int(bool(at_port(q4,'L') & 4))
    meet_at_q4=q4['owners']['a']==q4['owners']['L']
    success=(trigger is not None and trigger['h']==5 and trigger['sender_present']
             and first is not None and first['h']==Q4 and read==run['natural_gate'])
    subsequent = None
    if len(rows)>Q4+1:
        nxt=rows[Q4+1]
        subsequent=dict(size=len(nxt['ring']),owner=nxt['owners']['L'],word=at_port(nxt,'L'),
                        register=nxt['b']['ej'],gates=run['gates'][5])
    return dict(q3_incoming=incoming_a(rows,7),q4_incoming=incoming_a(rows,9),
                q3_word=at_port(rows[7],'L'),i5=subsequent,trigger_h=trigger['h'] if trigger else None,
                exchange=trigger['exchange'] if trigger else None,truth=int(run['natural_gate']),
                first_reunion_h=first['h'] if first else None, same_ports_Q4=meet_at_q4,
                q4_owners=q4['owners'],same_L_name_as_off=(q4['owners']['L']==baseline[Q4]['owners']['L']),
                q4_word=at_port(q4,'L'),q4_bit=read, q4_L_register=q4['b']['ej'], forecast_met=success,
                first_matter_geometry_difference=first_change(rows,baseline,geometry),
                first_a2_difference_at_reader=first_change(rows,baseline,lambda r: at_port(r,'a')&4))


def main(profile, tracefile):
    reference=json.loads(lzma.decompress(ARCHIVE.read_bytes()))
    journal=Journal()
    archive_names(reference,journal)
    horizon=16 if profile=='deep' else 4
    raw={}
    outcomes={}
    schedule_runs=0
    for lm in (5,3):
        inputs=[prep['prepare'](prep['decorate'](lm,5),[(3,0),(3,d)]) for d in (0,1)]
        paths=[history_from(x,'A',16) for x in inputs]
        for s,d in prior['MOVES']:
            state,swap=prior['initial_after_swap'](paths,s,d)
            key=f'{lm}5-{s}{d}'
            raw[key]={}
            archive=reference['trajectories'][key+'-held']['LR']['rows']
            outcomes[key]=dict(swap=swap,modes={})
            for mode in MODES:
                both={order:simulate(state,order,mode,horizon,journal) for order in ('LR','RL')}
                raw[key][mode]=both
                a,b=(both[o] for o in ('LR','RL'))
                if any(a[k]!=b[k] for k in ('rows','trigger','natural_gate')):
                    raise ValueError('Physical output or receiver disagrees between schedules')
                if a['natural_gate']!=(d==0):
                    raise ValueError('Unexpected starting preparation')
                if mode=='off':
                    baseline=a['rows']
                    if json.loads(json.dumps(baseline))!=archive[:len(baseline)]:
                        raise ValueError('Unmodified run differs from #69')
                outcomes[key]['modes'][mode]=measure(a,baseline)
                schedule_runs+=2
    logs=dict(format=1,names=journal.names,trajectories=raw)
    payload=json.dumps(logs,sort_keys=True,separators=(',',':')).encode()
    if tracefile:
        tracefile.write_bytes(lzma.compress(payload))
    scores={mode:sum(x['modes'][mode]['forecast_met'] for x in outcomes.values()) for mode in MODES}
    checks=dict(eight_preparations_and_both_schedules=len(outcomes)==8 and schedule_runs==48,
                native_sham_reproduces_archived_traces=True,edge_support_involution_and_totals=True,
                triggered_at_named_sender=all(
                    pair['LR']['trigger']['h']==5 and pair['LR']['trigger']['sender_present']
                    for modes in raw.values() for pair in modes.values()))
    print(json.dumps(dict(assertions=checks,profile=profile,last_h=2*horizon+1,
                          forecasts_met_out_of_eight=scores,verdict=('supported' if scores['conditional']==8 else 'refuted'),
                          cases=outcomes,trace_sha256=sha256(payload).hexdigest(),
                          dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
