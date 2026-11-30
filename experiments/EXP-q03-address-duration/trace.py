"""Read one differentiating history after the registered sweep on the two real preparations."""
from fractions import Fraction as F
import json
from pathlib import Path
import runpy

SWEEP = runpy.run_path(str(Path(__file__).with_name('check.py')))
M = SWEEP['M']


def read_history(placement):
    free, paths = M['PREVIOUS']['reference'](placement)
    path = paths['intact']
    addresses = SWEEP['DESIGN']['baseline_address']
    marks = tuple(M['anchor'](v,F(a)) for v,a in zip((path[0],path[-1]),addresses,strict=True))
    state = free[0]
    records = []
    for period, command in enumerate(('none','both','left')):
        start = 4*period
        names = M['hosts'](state,marks)
        words = [dict(state)[v] for v in names]
        next_state, flux = SWEEP['FLUX']['measured_period'](state,marks,start,command)
        port_state, ports = M['period'](state,marks,start,command)
        assert M['REF']['equal'](port_state,next_state)
        records.append(dict(start_F=start,command=command,initial_names=list(map(M['display'],names)),
                            initial_words=words,emitted=ports['emitted'],
                            absorptions=[r['absorbed'] for r in ports['reads']],
                            current_counts=flux['reads'][-1]['Q'],stock=flux['reads'][-1]['stock']))
        state = next_state
    return dict(placement=placement['name'],path='intact',addresses=addresses,periods=records)


def run():
    return [read_history(p) for p in SWEEP['DESIGN']['placements'] if p['name'] in ('reference','near_right')]


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
