"""Check the journal certificate using only integer words, names, sums and ordered cuts."""
from argparse import ArgumentParser
from pathlib import Path
import json
import lzma


def audit(path):
    with lzma.open(path, 'rt', encoding='utf-8') as f:
        data=json.load(f)
    pos={k:i+1 for i,k in enumerate(data['tags'])}
    by_name={tuple(n):i for i,n in enumerate(data['names'])}
    def at(tag, *args):
        return by_name[(tag,*args)]

    def material(cut):
        ring,registers=data['states'][cut[0]]
        i=next(i for i,(n,w) in enumerate(ring) if n==cut[pos['R']])
        registers={n:(e,j) for n,e,j in registers}
        return tuple((w,registers.get(n),tuple(t for t,p in pos.items() if cut[p]==n))
                     for n,w in ring[i:]+ring[:i])

    def one_j(a,b):
        x,c=data['states'][a[0]]
        y,d=data['states'][b[0]]
        assert x==y and a[1:]==b[1:]
        assert [(n,e,j+int(n==a[pos['R']])) for n,e,j in c]==[tuple(row) for row in d]

    def verify_short():
        src_node=at('v',at('r',at('atom',5)),at('l',at('atom',0)))
        bit_node=at('v',at('r',at('atom',4)),at('l',at('atom',5)))
        left=at('v',at('r',at('l',at('atom',4))),at('r',at('atom',4)))
        for order in ('LR','RL'):
            rows={(r['mode'],r['case']):r for r in data['short'] if r['order']==order}
            assert len(rows)==9
            for mode in ('I0','Q0','free'):
                p,j,no=[rows[mode,k] for k in ('port_yes','impulse_yes','common_no')]
                for r in (p,j,no):
                    assert r['cuts'][3][pos['L']]==left
                    ring,regs=data['states'][r['cuts'][3][0]]
                    assert [left,4,3] in regs
                    expected=2 if mode=='I0' or r is p else 6
                    assert dict(ring)[left]==r['reader']['word']==expected
                    if mode=='Q0':
                        assert r['reset']['owner']==src_node
                    if mode!='free':
                        erase=r['reset']
                        assert erase['before'][1:]==erase['after'][1:]
                        w,c=data['states'][erase['before'][0]]
                        v,d=data['states'][erase['after'][0]]
                        n=erase['owner']
                        assert [[o,b&~4 if o==n else b] for o,b in w]==v
                        assert [[o,e,0 if o==n else h] for o,e,h in c]==d
                if mode=='I0':
                    assert p['cuts']==j['cuts']==no['cuts']
                if mode=='Q0':
                    assert j['cuts'][1:]==no['cuts'][1:]
                    pa,na=p['cuts'][1],no['cuts'][1]
                    w,c=data['states'][pa[0]];v,d=data['states'][na[0]]
                    assert pa[1:]==na[1:] and c==d and [k for k,b in w]==[k for k,b in v]
                    assert [(k,a^b) for (k,a),(_,b) in zip(w,v) if a!=b]==[(bit_node,4)]
        return True

    assert verify_short()
    timelines=data['long']
    for row,alt in zip(timelines['LR']['steps'],timelines['RL']['steps'],strict=True):
        assert all(row[s]==alt[s] for s in ('before','I','Q'))
    rows=timelines['RL']['steps']
    starts=[tuple(material(c) for c in row['before']) for row in rows]
    starts.append(tuple(material(c) for c in timelines['RL']['end']))
    period=starts.index(starts[0],1)
    assert len(set(starts[:period]))==period
    assert len(rows)>=period and all(g==starts[t%period] for t,g in enumerate(starts))
    for i,row in enumerate(rows):
        for stage in ('before','I','Q'):
            one_j(*row[stage])
        assert row['Q']==(rows[i+1]['before'] if i+1<len(rows) else timelines['RL']['end'])
    assert rows[0]['before']!=rows[period-1]['Q']
    masked=[]
    for row in rows[:period]:
        gates=[{g['side']:g for block in blocks for g in block['gates']} for blocks in row['gates']]
        if all('R' in g for g in gates):
            a,b=[g['R']['candidate'] for g in gates]
            if (a[0]>abs(a[1]))!=(b[0]>abs(b[1])):
                left=[g for block in timelines['LR']['steps'][row['t']]['gates'][0]
                      for g in block['gates'] if g['side']=='L'][0]['candidate']
                assert left[0]<=abs(left[1])
                masked.append(row['t'])
    print(json.dumps(dict(material_period=period,checked_steps=len(rows),masked=masked,
                          short_cases=len(data['short'])),indent=2))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('trace',type=Path)
    audit(parser.parse_args().trace)
