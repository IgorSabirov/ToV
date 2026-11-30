"""Recover two spacetime events using only calibrated station time stamps (c=1)."""
from fractions import Fraction
import json
import sys


def measure(packet):
    if set(packet) != {'station_positions','ticks_per_time_unit','ticks'}:
        raise ValueError('Unexpected station record fields')
    left,right = map(Fraction, packet['station_positions'])
    rate = packet['ticks_per_time_unit']
    pairs = packet['ticks']
    if left >= right or not isinstance(rate,int) or rate<=0 or len(pairs)!=2:
        raise ValueError('Invalid station calibration or event count')
    events = []
    for ll,rr in pairs:
        if type(ll) is not int or type(rr) is not int:
            raise ValueError('Integer clock ticks required')
        t_left,t_right = Fraction(ll,rate),Fraction(rr,rate)
        x = (left+right+t_left-t_right)/2
        t = (t_left+t_right-(right-left))/2
        if not left <= x <= right:
            raise ValueError('Position outside the baseline')
        events.append((t,x))
    dt = events[1][0]-events[0][0]
    dx = events[1][1]-events[0][1]
    if dt<=0:
        raise ValueError('Strobe order violated')
    return dict(events=[[str(t),str(x)] for t,x in events],dt=str(dt),dx=str(dx))


if __name__ == '__main__':
    print(json.dumps([measure(packet) for packet in json.load(sys.stdin)]))
