"""Closed shell on the five #104 tips plus an added apex, hub and screen server."""
import argparse
from copy import deepcopy
from functools import lru_cache
from itertools import combinations
import json
from math import isclose, pi, sqrt
from pathlib import Path
import sys

from screen import ROOT as TRIANGLE, serve
from shell_geometry import (BASE, GRID, HUB, SHELL, axis_packet, base_audit, boundary,
                            contract, gather, radial_packet, radial_read, surface_read, vertices)

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'EXP-q04-tidal-clock'))
from geometry import R, levels, local_tide
from receiver import DEVICE_GAIN, RATE, discharge


@lru_cache(None)
def spring(shape, index):
    tide = local_tide(shape,2*index)
    return discharge(tide,DEVICE_GAIN,1/2048)


class Server:
    def __init__(self):
        self.middle = R['interact'](R['named']((1,2,12)),(1,-1))
        self.reunions = self.releases = 0
        self.elapsed = 0.

    def release(self, snapshot, label):
        idx, = (i for i,(_,w) in enumerate(snapshot) if w == label)
        self.elapsed += spring(tuple(levels(snapshot)),idx)
        self.releases += 1

    def serve_one(self, patch_name):
        # The serial actuator routes the next material event to this waiting patch.
        if sorted(w&12 for _,w in self.middle if w&12) != [4,8]:
            raise ValueError('Expected the two radiation ports')
        self.release(self.middle,4)
        joined = R['transport'](self.middle,2)
        if [w&12 for _,w in joined if w&12] != [12]:
            raise ValueError('Missing reunion')
        self.reunions += 1
        self.release(joined,12)
        self.middle = R['interact'](joined,(1,-1))

        return True

    def cut(self):
        name, = (u for u,w in self.middle if w == 4)
        n = 0
        while name[0] == 'l':
            n += 1
            name = name[1]
        if name != ('r',('atom',2)) or n != self.reunions:
            raise ValueError('Wrong address at shell latch')
        return n


def reject(packets, rod):
    try:
        surface_read(packets,rod)
    except ValueError:
        return True
    return False


def run(profile):
    depth = {'fast':3,'deep':7}[profile]
    src = json.loads((HERE.parent/'EXP-q04-echo-face'/(profile+'-echo.json')).read_text())
    archive = base_audit(src)
    points = vertices((0,0))
    # A common unit rod is read once by each channel. No later calibrations.
    ref = dict(H=HUB, U=tuple(x+(i==0) for i,x in enumerate(HUB)))
    edge_rod = axis_packet(ref,'HU')['HU'][0]
    ray_rod = radial_packet({'U':ref['U']})['U']
    repeats = []
    for a in archive:
        setup = vertices(a['detent'])
        values,_ = surface_read(gather(setup),edge_rod)
        repeats.append(dict(detent=a['detent'],volume=sum(values.values()),
                            two_base_cells=sum(values[''.join(sorted(f))] for f in BASE),
                            radius=radial_read(radial_packet(setup),ray_rod)))
    heldout = vertices((1,1))
    native = Server()
    parallel = Server()
    frontier = [('',TRIANGLE)]
    rows = []
    for j in range(depth+1):
        packets = gather(points)
        recovered,nfaces = surface_read(packets,edge_rod)
        echoes = radial_packet(points)
        row = dict(level=j,cells=recovered,matched_faces=nfaces,volume=sum(recovered.values()),
                   radial_echoes=echoes,outer_radius=radial_read(echoes,ray_rod),
                   axial_half_height=echoes['A']/ray_rod,
                   a2_trailing_zeros=native.cut(),reunions=native.reunions,
                   releases=native.releases,spring_tick=int(RATE*native.elapsed),
                   parallel_reunions=parallel.reunions,parallel_spring_tick=int(RATE*parallel.elapsed))
        second_cells,_ = surface_read(gather(heldout),edge_rod)
        row.update(heldout_11_volume=sum(second_cells.values()),
                   heldout_11_outer_radius=radial_read(radial_packet(heldout),ray_rod))
        rows.append(row)
        if j == depth:
            break
        old_count = native.reunions
        count,frontier,digest = serve(frontier,native.serve_one)
        row.update(served_patches=native.reunions-old_count,patch_digest=digest)
        if count != row['served_patches']:
            raise ValueError('Unserviced patch')
        parallel.serve_one("broadcast")
        points = contract(points)
        heldout = contract(heldout)

    bad = deepcopy(gather(vertices((0,0))))
    first = next(iter(bad))
    bad[first][1][first[:2]][0] += 2
    missing = gather(vertices((0,0)))
    missing.pop(first)
    reversed_face = gather(vertices((0,0)))
    orientation,p = reversed_face[first]
    reversed_face[first] = -orientation,p
    dimension_counts = [len({s for f in SHELL for s in combinations(f,k)}) for k in range(1,5)]
    dt = pi*(sqrt(7)+sqrt(11/8))/2
    # A common finite prefix followed by a locked actuator.
    stop = 2
    stopped = vertices((0,0))
    lock = []
    for j in range(depth+1):
        v,_ = surface_read(gather(stopped),edge_rod)
        lock.append(dict(radius=radial_read(radial_packet(stopped),ray_rod),volume=sum(v.values())))
        if j < stop:
            stopped = contract(stopped)
    try:
        serve([("missing", TRIANGLE)],lambda _: False)
        missing_ack_blocks = False
    except RuntimeError:
        missing_ack_blocks = True
    exact_radii = {k:sqrt(sum((x-h)**2 for x,h in zip(tip,HUB)))
                   for k,tip in vertices((0,0)).items()}
    checks = dict(
        base_has_six_free_faces=len(boundary({'OXPY':1,'OXPZ':-1}))==6,
        closed_oriented_3_chain=not boundary(SHELL) and dimension_counts==[6,14,16,8],
        each_face_read_twice_in_opposite_orientations=all(row['matched_faces']==16 for row in rows),
        one_calibration=edge_rod==ray_rod==2*GRID,
        original_base_volumes=all(abs(r['two_base_cells']/a['observed_pair_volume']-1)<.025
                                  for r,a in zip(repeats,archive)),
        five_tips_admit_also_abstract_gluing=all(min(a['abstract_five_volumes'].values())>0 for a in archive),
        ambient_gram_changes_sign=set(a['ambient_gram_determinant_sign'] for a in archive)=={-1,1},
        radial_forecast_on_all_six_tips=all(ticks/ray_rod-1/GRID < exact_radii[k]/2**row['level']
            <= ticks/ray_rod for row in rows for k,ticks in row['radial_echoes'].items()),
        heldout_11_after_same_calibration=all(isclose(row['heldout_11_volume']*8**row['level'],
            repeats[2]['volume']) and row['heldout_11_outer_radius']-1/GRID < sqrt(108)/2**row['level']
            <= row['heldout_11_outer_radius'] for row in rows),
        missing_ack_blocks_shell=missing_ack_blocks,
        radial_enclosure=all(row['outer_radius']-1/GRID < sqrt(174)/2**row['level'] <= row['outer_radius']
                             for row in rows),
        axial_scale_halves=all(r['axial_half_height']==6/2**r['level'] for r in rows),
        volume_eighth=all(isclose(b['volume']*8,a['volume'],rel_tol=1e-13) for a,b in zip(rows,rows[1:])),
        same_radius_different_volume=repeats[0]['radius']==repeats[1]['radius'] and
                                      repeats[0]['volume'] != repeats[1]['volume'],
        screen_counts=all(row['served_patches']==4**row['level'] for row in rows[:-1]),
        actual_releases_and_addresses=all(row['a2_trailing_zeros']==(4**row['level']-1)//3 and
                                    row['releases']==2*row['reunions'] for row in rows),
        numerical_spring_agrees=all(abs(row['spring_tick']/RATE-row['reunions']*dt)
                                    < 1/RATE + 1e-7*row['reunions'] for row in rows),
        parallel_changes_clock=all(row['parallel_reunions']==row['level'] for row in rows),
        altered_edge_rejected=reject(bad,edge_rod),missing_facet_rejected=reject(missing,edge_rod),
        reversed_facet_rejected=reject(reversed_face,edge_rod),
        missing_radial_echo_rejected=radial_read({'A':ray_rod},ray_rod) is None,
        locked_tail_shares_prefix=all(lock[j]['radius']==rows[min(j,stop)]['outer_radius'] and
            lock[j]['volume']==rows[min(j,stop)]['volume'] for j in range(depth+1)))
    return dict(profile=profile,assertions=checks,unit_rod=[edge_rod,ray_rod],spring_cycle=dt,
                incidence=SHELL,f_vector=dimension_counts,archived_echoes=archive,
                geometries=repeats,levels=rows,locked_actuator=lock,
                native_shell_radius=None,native_shell_volume=None,native_BH1_proper_time=None)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',required=True,choices=('fast','deep'))
    result = run(parser.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
    sys.exit(0 if all(result['assertions'].values()) else 1)
