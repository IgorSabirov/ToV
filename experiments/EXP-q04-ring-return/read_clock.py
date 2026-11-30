"""Decode anonymous pairs from a single station using one reference packet."""
from fractions import Fraction
import json
import sys


def elapsed(packet):
    if not isinstance(packet, list) or len(packet) != 2 or any(type(t) is not int for t in packet):
        raise ValueError('A clock record must contain exactly two integer stamps')
    a, b = packet
    if b <= a:
        raise ValueError('Return must follow emission')
    return b-a


if __name__ == '__main__':
    data = json.load(sys.stdin)
    base = elapsed(data['reference'])
    print(json.dumps([str(Fraction(elapsed(pair), base)) for pair in data['packets']]))
