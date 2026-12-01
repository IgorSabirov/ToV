"""Independent timing, reverse scattering and identity controls."""
from collections import Counter
from itertools import product
from pathlib import Path
import json
from random import Random
from experiment import run
from memory import trap, Receiver

ROOT=Path(__file__).resolve().parent


def inverse_test():
    rng=Random(2443)
    for _ in range(8192):
        state=[tuple(rng.randrange(2) for _ in range(4)) for j in range(6)]
        wall=rng.randrange(2)
        gate=[trap(state[j+1][1] if j+1<len(state) else wall, m)
              for j,m in enumerate(state)]
        # After undoing transport, the inverse restores the deeper controls first.
        ahead=wall
        for j in reversed(range(len(state))):
            gate[j]=trap(ahead,gate[j])
            ahead=gate[j][1]
        assert gate==state
    return 8192


def train(bits,two):
    box=Receiver(two_layers=two)
    outputs=[]
    leaks=[]
    for t,bit in enumerate(tuple(bits)+(0,)*10):
        word,pulses,overflow=box.step(8|bit)
        assert word==8
        if pulses[0]:
            outputs.append(t)
        if overflow:
            leaks.append(t)
    return outputs, leaks


def main():
    rows=json.loads((ROOT/'reference.json').read_text())
    same=0
    for row in rows:
        z=run(row,two_layers=True)
        assert z['hits']==row['hits']
        expected=[] if row['omitted'] else [row['hits'][-1][0]]
        assert z['output']==expected and [t for t,n in z['named_splits']]==[t+1 for t in expected]
        same+=1
    stats=Counter()
    for bits in product((0,1),repeat=12):
        arrivals=[i for i,v in enumerate(bits) if v]
        expected=arrivals[5:6]
        for two in (False,True):
            out,leaks=train(bits,two)
            stats[str(two)+'_match']+=out==expected
            if two or all(b-a>=2 for a,b in zip(arrivals,arrivals[1:])):
                assert out==expected
            if len(arrivals)<6:
                assert not out
    complete=next(r for r in rows if r['gap']==2 and r['mask']=='011111' and not r['omitted'])
    missing=next(r for r in rows if r['gap']==2 and r['mask']=='011111' and r['omitted']==[0])
    diff=run({**missing,'extra_packets':[[39,1]]})
    valid=run(complete)
    assert [h[0] for h in diff['hits']]==[h[0] for h in valid['hits']]
    assert sorted(h[1] for h in diff['hits'])==[1,1,2,3,4,5]
    assert all(diff[k]==valid[k] for k in ('output','named_splits','timeline','captures'))
    result=dict(two_layer_coupled_cases=same,bit_trains=4096,bit_train_matches=dict(stats),
                coupled_closed_gate_inverse_tests=inverse_test(),
                six_consecutive={str(two):train((1,)*6,two) for two in (False,True)},
                duplicate=dict(hits=diff['hits'],output=diff['output'],split=diff['named_splits']))
    (ROOT/'stress.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(json.dumps(result))
if __name__=='__main__':
    main()
