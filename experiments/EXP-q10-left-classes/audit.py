"""Independently read the orbit certificate and derive the optimal decoders from its recorded words."""
import argparse
from itertools import combinations
import json
import lzma
from math import lcm
from pathlib import Path

RESULTS=Path(__file__).resolve().parents[2]/'results'


class Reader:
    def __init__(self,path):
        self.data=json.loads(lzma.decompress(path.read_bytes()))
        self.names=[]
        for op,*refs in self.data['names']:
            self.names.append((op,*(refs if op=='atom' else [self.names[k] for k in refs])))

    def state(self,cut):
        idx,*ids=cut
        marks=tuple(self.names[k] for k in ids)
        ring,regs=self.data['states'][idx]
        pivot=next(i for i,(k,_) in enumerate(ring) if k==ids[2])
        cycle=tuple((self.names[k],w) for k,w in ring[pivot:]+ring[:pivot])
        return cycle,{self.names[k]:(e,j) for k,e,j in regs},marks


def material(state):
    ring,regs,marks=state
    return tuple((w,regs.get(n),tuple(i for i,x in enumerate(marks) if x==n)) for n,w in ring)


def local(state):
    ring,regs,marks=state
    return dict(ring)[marks[3]],regs[marks[3]]


def shifted(a,b,offset):
    ring,regs,marks=a
    e,j=regs[marks[2]]
    return (ring,{**regs,marks[2]:(e,j+offset)},marks)==b


def archived_matches(reader,lookup):
    early=Reader(RESULTS/'RUN-20261130-3daf715bb7e1/trace.json.xz')
    previous=Reader(RESULTS/'RUN-20261130-a84832339d04/trace.json.xz')
    count=0
    for r in early.data['traces']:
        target=lookup[r['left'],r['right'],r['order']]
        for t,s in enumerate(r['steps']):
            for k in ('I','Q'):
                assert early.state(s[k])==reader.state(target['steps'][t][k])
                count+=1
    for r in previous.data['trajectories']+previous.data['validation']:
        ml,mr,l,j=r['case']
        if (ml,mr)==(5,5) and l in (1,2) and r['mode']=='free':
            target=lookup[l,j,r['order']]
            for h,c in enumerate(r['cuts']):
                assert previous.state(c)==reader.state(target['steps'][h//2][('I','Q')[h%2]])
                count+=1
    return count


def audit(path):
    reader=Reader(path)
    lookup={(r['left'],r['right'],r['order']):r for r in reader.data['runs']}
    assert len(lookup)==len(reader.data['runs'])==20
    archive_checks=archived_matches(reader,lookup)
    groups={}
    for l in (1,2):
        readings={};histories={};periods={};truth={}
        for j in range(-2,3):
            a,b=[lookup[l,j,o] for o in ('LR','RL')]
            assert a['end']==b['end']
            for x,y in zip(a['steps'],b['steps'],strict=True):
                assert all(x[k]==y[k] for k in ('before','I','Q'))
            steps=b['steps']
            starts=[material(reader.state(s['before'])) for s in steps]+[material(reader.state(b['end']))]
            p=starts.index(starts[0],1)
            assert p==b['period'] and len(set(starts[:p]))==p
            assert all(v==starts[t%p] for t,v in enumerate(starts))
            for t,s in enumerate(steps):
                assert s['Q']==(steps[t+1]['before'] if t+1<len(steps) else b['end'])
            path_states=[reader.state(s[k]) for s in steps for k in ('I','Q')]
            assert all(material(v)==material(path_states[h%(2*p)]) for h,v in enumerate(path_states))
            histories[j]=[reader.state(steps[0]['before'])]+path_states
            readings[j]=[local(v) for v in path_states[:2*p]]
            periods[j]=p
            gate,=[g for block in steps[0]['gates'] for g in block['gates'] if g['side']=='R']
            assert gate['candidate']==[4,j+3] and gate['eligible']==(abs(j+3)<4)
            truth[j]=int(gate['eligible'])
        same=set()
        for a,b in combinations(range(-2,3),2):
            ra,rb=readings[a],readings[b]
            first=next((h for h in range(lcm(len(ra),len(rb))) if ra[h%len(ra)]!=rb[h%len(rb)]),None)
            if first is None:
                # Check equality of the actual names and full support on a joint period.
                horizon=lcm(periods[a],periods[b])
                assert len(histories[a])>2*horizon and len(histories[b])>2*horizon
                assert all(shifted(x,y,b-a) for x,y in zip(histories[a][:2*horizon+1],
                                                           histories[b][:2*horizon+1],strict=True))
                same.add((a,b))
            else:
                assert first==13  # output Q6, histories indexed from output I0
                assert all(shifted(x,y,b-a) for x,y in zip(histories[a][:13],histories[b][:13],strict=True))
                x,y=histories[a][13],histories[b][13]
                assert x[2][3]==y[2][3] and local(x)==local(y)
                assert len(x[0])!=len(y[0])
                assert histories[a][14][2][3]!=histories[b][14][2][3]
        classes=sorted({tuple(b for b in range(-2,3) if a==b or tuple(sorted((a,b))) in same)
                        for a in range(-2,3)})
        expected_bits={j:(readings[j][13][0]>>2)&1 for j in readings}
        assert all((expected_bits[a]==expected_bits[b])==((a,b) in same) for a,b in combinations(readings,2))
        score=sum(max(sum(truth[j]==v for j in c) for v in (0,1)) for c in classes)
        assert sum((1-bit)==truth[j] for j,bit in expected_bits.items())==score
        groups[l]=dict(classes=classes,periods=periods,best_G0=score,best_exact=len(classes))
    print(json.dumps(dict(groups=groups,archived_halfcuts=archive_checks),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('trace',type=Path)
    audit(parser.parse_args().trace)
