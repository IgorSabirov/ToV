"""Measure a gated instrument at the original split and reunion events."""
import argparse
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import sys

import numpy as np
from apparatus import DETENTS, Exchange, assembly, decode, reconstruct

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'EXP-r130-crosscheck'))
import r130_reference as r


def native_ranging(middle, holders):
    # Tag a/b pilot ports on a passive copy of the same post-I incidence.
    # All three material vertices are neighbours. Q reunites opposite
    # pilots on their common seam for exactly one assignment of direction.
    labels = dict(O=holders[4], X=holders[8], Y=holders[1], Z=holders[2])
    gaps = {}
    for first,second in combinations(labels,2):
        u,v = labels[first],labels[second]
        if u == v:
            gaps[first+second] = 0
            continue
        hits = 0
        for a,b in ((u,v),(v,u)):
            pilots = tuple((n,int(n==a)+2*int(n==b)) for n,_ in middle)
            after = r.transport(pilots)
            hits += sum(word==3 for _,word in after)
        if hits != 1:
            raise ValueError('Missing or ambiguous longitudinal meeting')
        gaps[first+second] = 1
    return gaps


def orbit(depth, rotated=False):
    ring = r.named((1,2,12))
    if rotated:
        ring = tuple((('atom',11+i),w) for i,(_,w) in enumerate(ring))
        ring = ring[1:]+ring[:1]
    atom, = (u for u,w in ring if w==12)
    expected = r.right(atom)
    address = '1'
    for j in range(depth+1):
        middle = r.interact(ring,(1,-1))
        holders = {bit:next(u for u,w in middle if w&bit) for bit in (1,2,4,8)}
        if holders[4] != expected or holders[1]!=holders[2] or len(set(holders.values()))!=3:
            raise ValueError('Named event or native port incidence changed')
        after = r.transport(middle,2)
        # Isolate each actual occupied bit for this Q and reassemble the word.
        pieces = [r.transport(tuple((u,w&bit) for u,w in middle),2) for bit in (1,2,4,8)]
        if any(sum(w for _, w in piece)!=bit for piece,bit in zip(pieces,(1,2,4,8))):
            raise ValueError('A marker changed channel')
        combined = tuple((u,sum(piece[i][1] for piece in pieces)) for i,(u,_) in enumerate(after))
        if not r.equal(combined,after) or not r.equal(after,r.forward(ring,(1,-1))):
            raise ValueError('Pulse transport changed the material orbit')
        reunion = any(w&12==12 for _,w in after)
        if not reunion:
            raise ValueError('Reunion missing')
        yield dict(event=address, reunion=reunion, gaps=native_ranging(middle,holders))
        expected, address = r.left(expected), address+'0'
        ring = after


def study(resolution, depth):
    medium = Exchange(resolution)
    rod = medium.calibrate()
    # Pulses in the same layout have the same causal response. The counter
    # origins are set independently on each event during the two acquisitions.
    def acquire(detent, scale=1, enabled=(True,True,True), zero=0):
        packet = medium.record(assembly(detent,scale),enabled,zero)
        distances = decode(packet,rod)
        return packet, distances, reconstruct(distances)
    rows = []
    for detent in DETENTS:
        packet, distances, cell = acquire(detent)
        tips = assembly(detent)
        truth = abs(np.linalg.det([np.subtract(tips[s],tips['O']) for s in 'XYZ']))/6
        rows.append(dict(detent=detent,raw=packet,distances=distances,cell=cell,
                         fixture_volume=truth,relative_error=abs(cell['volume']/truth-1)))
    blocks = {}
    for key,enabled in [('Y_off',(True,False,True)),('Z_off',(True,True,False)),
                        ('both_off',(True,False,False))]:
        packet,d,cell = acquire(DETENTS[0],enabled=enabled)
        blocks[key]=dict(reachable=[k for k,x in d.items() if x is not None],
                         volume=cell, armed=packet['armed'])
    half_packet,_,small = acquire(DETENTS[0],.5)
    # Reject a dropped return instead of filling the gap with a default.
    damaged = medium.record(assembly(DETENTS[0]))
    damaged['clocks']['OY'][0] = None
    loss_rejected = reconstruct(decode(damaged,rod)) is None
    coincident = assembly(DETENTS[0])
    coincident['Z'] = coincident['Y']
    collapsed_d = decode(medium.record(coincident),rod)
    collapsed_cell = reconstruct(collapsed_d)
    event_log, native_gaps = [], None
    states = Counter()
    position = 0
    for event in orbit(depth):
        packet,_,cell = acquire(DETENTS[position],zero=5000*len(event_log))
        if cell != rows[position]['cell']:
            raise ValueError('Changing counter origins changed the reconstruction')
        event_log.append([event['event'],position,packet['last_echo']])
        if native_gaps is None:
            native_gaps = event['gaps']
        if event['gaps'] != native_gaps:
            raise ValueError('Native measurements changed between cuts')
        states[position]+=1
        # Advance the material actuator only after the actual Q reunion.
        if event['reunion']:
            position = (position+1)%len(DETENTS)
    rerun = []
    for event in orbit(depth,rotated=True):
        rerun.append(event['event'])
    # A control carriage remains fixed on every original named event.
    fixed_volumes = [acquire(DETENTS[0],zero=7000*j)[2]['volume'] for j in range(depth+1)]
    # #101 has E_Q=-6/11 at this port, gain 1/2. From rest to its first zero.
    wait_to_Q = math.pi/2/math.sqrt(1-.5*6/11)
    last = max(row[2] for row in event_log)
    return dict(resolution=resolution,rod_roundtrip=rod,rows=rows,blocks=blocks,
                native_meeting_gaps=native_gaps, native_gram=reconstruct(native_gaps),
                coincident_extended_YZ=collapsed_d['YZ'], coincident_cell=collapsed_cell,
                half_scale_volume=small['volume'], half_scale_echo=half_packet['last_echo'],
                half_scale_ratio=small['volume']/rows[0]['cell']['volume'],
                event_log=event_log, detent_counts=dict(states),
                renamed_same_addresses=rerun==[row[0] for row in event_log],
                fixed_volume_range=[min(fixed_volumes),max(fixed_volumes)],
                missing_echo_rejected=loss_rejected, exchange_mass_error=medium.mass_error,
                direct_3d_scatter_error=medium.check_direct(), latest_echo_time=last/medium.rate,
                instrument_tick=1/medium.rate, native_wait_to_Q=wait_to_Q)


def run(profile):
    depth = 64 if profile=='deep' else 16
    coarse = study(1,depth)
    data = study(2,depth) if profile=='deep' else coarse
    # Every test uses rounded clocks. These tolerances apply to the finite
    # phantom with the defined resolutions, not to a physical detector noise floor.
    def errors(data):
        return (max(row['relative_error'] for row in data['rows']),
                max(abs(row['cell']['heldout_ZP_predicted']-row['cell']['heldout_ZP_read'])
                    for row in data['rows']))
    err,held = errors(data)
    ce,ch = errors(coarse)
    blocks=data['blocks']
    checks = dict(all_same_named_cuts=len(set(s[0] for s in data['event_log']))==depth+1
                  and data['renamed_same_addresses'],
        native_zero_and_five_meetings=data['native_meeting_gaps']==dict(OX=1,OY=1,OZ=1,XY=1,XZ=1,YZ=0)
                and not data['native_gram']['positive'] and np.allclose(
                    data['native_gram']['eigenvalues'], [0,(3-math.sqrt(3))/2,(3+math.sqrt(3))/2]),
        colocated_tips_zero=data['coincident_extended_YZ']==0 and not data['coincident_cell']['positive'],
        conserved_exchange=data['exchange_mass_error']<1e-13 and data['direct_3d_scatter_error']<1e-15,
        echoes_precede_Q=data['latest_echo_time']<data['native_wait_to_Q'],
        four_positive_cells=all(row['cell']['positive'] for row in data['rows']),
        blind_volume_accuracy=err<.04, fifth_tip_without_refit=held<.3,
        independent_y_knockout=blocks['Y_off']['reachable']==['OX','OZ','XZ'],
        independent_z_knockout=blocks['Z_off']['reachable']==['OX','OY','XY'],
        axial_only=blocks['both_off']['reachable']==['OX'],
        unreachable_cell=all(b['volume'] is None for b in blocks.values()),
        loss_rejected=data['missing_echo_rejected'],
        half_scale_check=abs(data['half_scale_ratio']*8-1)<.04,
        static_and_switched_share_events=data['fixed_volume_range'][0]==data['fixed_volume_range'][1]
                and len(set(round(row['cell']['volume'],3) for row in data['rows']))==4,
        refinement=(profile=='fast' or (err<ce and held<ch)))
    return dict(profile=profile,study=data,coarse_max_errors=dict(volume_fraction=ce,heldout_length=ch),
                max_errors=dict(volume_fraction=err,heldout_length=held),
                native=dict(cuts=depth+1,reunions_between=depth,checked_single_bit_Q=4*(depth+1),
                            simultaneous_ports=4,distinct_native_sites=3),
                assertions={k:bool(v) for k,v in checks.items()},dependencies={'numpy':np.__version__})


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    result=run(parser.parse_args().profile)
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
