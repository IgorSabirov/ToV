"""Read the compressed experiment and compare named records without importing the model."""
import argparse
from collections import Counter
import json
import lzma
from pathlib import Path

RESULTS=Path(__file__).resolve().parents[2]/'results'


class Cuts:
    def __init__(self,path):
        with lzma.open(path,'rt',encoding='utf-8') as stream:
            self.data=json.load(stream)
        self.names=[]
        for op,*args in self.data['names']:
            self.names.append((op,*(args if op=='atom' else [self.names[i] for i in args])))
        self.tags=self.data['tags']

    def view(self,cut):
        idx,*owners=cut
        ring,regs=self.data['states'][idx]
        ix=next(i for i,(n,_) in enumerate(ring) if n==owners[self.tags.index('R')])
        cycle=[(self.names[n],w) for n,w in ring[ix:]+ring[:ix]]
        return cycle,{self.names[n]:(e,j) for n,e,j in regs},dict(zip(self.tags,[self.names[i] for i in owners]))


def totals(view):
    cycle,regs,_=view
    plus=sum(bool(w&4) for _,w in cycle)
    minus=sum(bool(w&8) for _,w in cycle)
    return [plus+minus+sum(e for e,_ in regs.values()),plus-minus+sum(j for _,j in regs.values())]


def shift(a,b,delta):
    ring,regs,marks=a
    n=marks['R']; e,j=regs[n]
    return (ring,{**regs,n:(e,j+delta)},marks)==b


def earlier(current,rows):
    old=Cuts(RESULTS/'RUN-20261130-a84832339d04/trace.json.xz')
    count=0
    for r in old.data['trajectories']+old.data['validation']:
        ml,mr,l,j=r['case']
        if (ml,mr)!=(5,5) or l not in (1,2) or r['mode']!='free':
            continue
        new=rows[l,j,r['order']]['steps']
        for h,c in enumerate(r['cuts'][:14]):
            assert current.view(new[h//2][('I','Q')[h%2]])==old.view(c)
            count+=1
    assert count==160
    for l,rid,key in [(1,'RUN-20261130-30de716eb5bc','runs'),(2,'RUN-20261130-4f461f196ef1','long')]:
        old=Cuts(RESULTS/rid/'trace.json.xz')
        for order in ('LR','RL'):
            for j in (0,1):
                for a,b in zip(rows[l,j,order]['steps'],old.data[key][order]['steps'][:7],strict=True):
                    for phase in ('I','Q'):
                        assert current.view(a[phase])==old.view(b[phase][j]); count+=1
    return count


def audit(path):
    c=Cuts(path)
    traces=c.data['traces']
    rows={(r['left'],r['right'],r['order']):r for r in traces}
    assert len(rows)==len(traces)==20
    scores=Counter()
    for (l,j,order),r in rows.items():
        steps=r['steps']; baseline=rows[l,0,order]['steps']
        assert len(steps)==7
        for t,step in enumerate(steps):
            other=rows[l,j,'LR']['steps'][t]
            assert all(step[k]==other[k] for k in ('before','I','Q'))
            assert totals(c.view(step['before']))==totals(c.view(step['I']))==totals(c.view(step['Q']))
            assert t==0 or step['before']==steps[t-1]['Q']
            for k in (('before','I','Q') if t<6 else ('before',)):
                assert shift(c.view(baseline[t][k]),c.view(step[k]),j)
        historical=int(abs(j+3)<4)
        initial=[g for b in steps[0]['gates'] for g in b['gates'] if g['side']=='R']
        assert [int(g['eligible']) for g in initial]==([historical] if order=='RL' else [])
        right,=steps[6]['gates']
        g,=right['gates']; assert right['block']==['R'] and g['candidate']==[2,j-1]
        decision=int(abs(j-1)<2)
        assert g['eligible']==g['used']==decision
        incoming,rc,marked=c.view(steps[6]['before'])
        middle,regs,marks=c.view(steps[6]['I'])
        after,last,end=c.view(steps[6]['Q'])
        a1=('atom',1); a2=('atom',2); join=('v',a1,a2); atom0=('atom',0)
        centre=('v',('r',('l',atom0)),('r',atom0))
        expected_neighbour=join if decision else a1
        expected_owner=('v',('r',atom0),a1 if decision else ('l',a1))
        idx=next(i for i,(n,_) in enumerate(middle) if n==centre)
        neighbour,v=middle[(idx+1)%len(middle)]
        assert len(incoming)==8 and marked['R']==a2 and rc[a2]==(3,j)
        assert len(middle)==8-decision and marks['R']==(join if decision else a2)
        assert marks['L']==centre and dict(middle)[centre]==6 and regs[centre]==(5,l+2)
        assert neighbour==expected_neighbour and v==(7 if decision else 1)
        left=end['L']; word=dict(after)[left]
        assert left==expected_owner and last[left]==regs[centre]
        assert word==((6&10)|(v&5))==(7 if decision else 3)
        D=(word>>2)&1
        assert D==r['D']==decision
        scores[order,'I6']+=D==decision
        scores[order,'I0']+=D==historical
    controls=c.data['controls']
    assert {(x['left'],x['order'],x['origin'],x['destination']) for x in controls}=={
        (l,o,a,b) for l in (1,2) for o in ('LR','RL') for a,b in [(-1,0),(0,-1)]} and len(controls)==8
    for x in controls:
        l,o,a,b=[x[k] for k in ('left','order','origin','destination')]
        dest=rows[l,b,o]['steps'][6]
        assert x['before']==rows[l,a,o]['steps'][6]['before'] and x['changed']==dest['before']
        assert shift(c.view(x['before']),c.view(x['changed']),b-a)
        assert x['totals']==[totals(c.view(x[k])) for k in ('before','changed')]
        assert all(x[k]==dest[k] for k in ('I','Q','gates'))
    comparisons=earlier(c,rows)
    print(json.dumps(dict(cases=len(rows),crossovers=len(controls),archived_halfcuts=comparisons,
                          matches={o:{t:scores[o,t] for t in ('I6','I0')} for o in ('LR','RL')}),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('trace',type=Path)
    audit(parser.parse_args().trace)
