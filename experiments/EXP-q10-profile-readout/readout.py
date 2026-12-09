"""Classify four integer ticks using an area-calibrated, frozen ratio table."""
import argparse
import json
from pathlib import Path


def classify(ticks, ratios):
    if len(ticks) != 4 or any(type(t) is not int for t in ticks):
        raise ValueError('Expected four integer ticks')
    a,b,c,d = ticks
    first, last = b-a,d-c
    if min(first,last) <= 1 or b >= c:
        raise ValueError('Unresolved or unordered clock intervals')
    lo,hi = (last-1)/(first+1), (last+1)/(first-1)
    return {'D_over_C_interval': [lo,hi],
            'compatible': sorted(shape for shape,r in ratios.items() if lo <= r <= hi)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['reference','second','null'])
    parser.add_argument('window', choices=['1.1','1.6'])
    parser.add_argument('ticks', type=int, nargs=4)
    args = parser.parse_args()
    table = json.loads(Path(__file__).with_name('forecasts.json').read_text())[args.case]
    ratios = {s: row['windows'][args.window]['D_over_C'] for s,row in table.items()}
    print(json.dumps(classify(args.ticks, ratios), indent=2))
