"""Make clock records from a real port update and a model relativistic absorber."""
import argparse
import json
import math
from pathlib import Path
import sys

from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-contact-recoil'))
from model import R, State, contact, forward, transport


def absorb_from_ring(p, channel):
    ring = R['named']((1,1,13,2,13,2))
    initial = State(ring, {ring[3][0]:(3,p), ring[5][0]:(3,-p)})
    first = forward(initial)
    seam = R['join'](ring[3][0], ring[4][0])
    if seam not in dict(first.ring):
        raise ValueError('First contact failed to produce the marked seam')
    source = contact(first)
    names = [n for n,_ in source.ring]
    owner = seam if seam in names else R['left'](seam)
    k = names.index(owner)
    # A b port goes to J(R(owner),L(next)); an a port goes to J(R(prev),L(owner)).
    right_index = k if channel == 'a2' else (k+1) % len(names)
    target = R['join'](R['right'](names[right_index-1]), R['left'](names[right_index]))
    free = transport(source)
    mask = 4 if channel == 'a2' else 8
    if bool(dict(source.ring)[owner] & mask) != bool(dict(free.ring)[target] & mask):
        raise ValueError('Occupied port not delivered to its assigned receiver')
    hit = channel != 'off' and bool(dict(free.ring)[target] & mask)
    outgoing = tuple((n,bits & ~mask if hit and n==target else bits) for n,bits in free.ring)
    remaining = State(outgoing, free.carriers.copy())
    ein, jin = free.totals()
    eout, jout = remaining.totals()
    absorbed = ein-eout, jin-jout
    sign = 1 if channel=='a2' else -1
    if (ein,jin)!=(10,0) or absorbed != (int(hit), sign*int(hit)):
        raise ValueError('Ring energy or momentum loss inconsistent with absorbed port')
    return absorbed, (eout,jout), owner, target


def update_rest_frame(rest, energy, momentum):
    # Project each increment of the incoming null four-vector on the instantaneous
    # timelike and spacelike axes. q is absorbed energy, not elapsed lab time.
    if energy == 0:
        return rest, 0.
    sigma = momentum/energy
    def force(q, state):
        mass, eta = state
        doppler = math.exp(-sigma*eta)
        return doppler, sigma*doppler/mass
    path = solve_ivp(force, [0.,energy], (rest,0.), method='DOP853', rtol=1e-12, atol=1e-14)
    if not path.success:
        raise ValueError(path.message)
    return tuple(map(float,path.y[:,-1]))


def take_stamps(eta, times, stations, rate, origin):
    # Null coordinates on the coasting worldline; find each laboratory strobe in
    # proper time. A right-going ray conserves u and a left-going ray conserves v.
    left, right = stations
    low_rate, high_rate = math.exp(-eta), math.exp(eta)
    stamps = []
    for pulse in times:
        lo, hi = 0., pulse
        for _ in range(55):
            tau = (lo+hi)/2
            if tau*(low_rate+high_rate)/2 < pulse:
                lo = tau
            else:
                hi = tau
        tau = (lo+hi)/2
        u, v = -origin+tau*low_rate, origin+tau*high_rate
        left_arrival, right_arrival = v-left, u+right
        if min(left_arrival,right_arrival) <= pulse:
            raise ValueError('Emitter outside station baseline')
        stamps.append([round(rate*left_arrival), round(rate*right_arrival)])
    return dict(station_positions=stations, ticks_per_time_unit=rate, ticks=stamps)


def capture(config):
    packets = []
    for q in config['trials']:
        absorbed, ring_after, src, dst = absorb_from_ring(q['p'],q['channel'])
        mass, eta = update_rest_frame(config['rest_energy'], *absorbed)
        energy, momentum = mass*math.cosh(eta), mass*math.sinh(eta)
        residuals = [ring_after[0]+energy-(10+config['rest_energy']), ring_after[1]+momentum]
        packets.append(dict(
            station_packet=take_stamps(eta,config['strobe_times'],config['stations'],
                                       q['clock_rate'],q['origin']),
            audit=dict(source=src, destination=dst, absorbed=absorbed, ring_after=ring_after,
                       rest_energy_after=mass, total_residuals=residuals)))
    return packets


if __name__ == '__main__':
    print(json.dumps(capture(json.load(sys.stdin)),allow_nan=False))
