"""Verify the prefix, crossed steps and period from two published archives, without dynamics imports."""
import argparse
import json
import lzma
from pathlib import Path


class Cuts:
    def __init__(self, path):
        with lzma.open(path,'rt',encoding='utf-8') as source:
            self.data=json.load(source)
        self.names=[]
        for op,*arguments in self.data['names']:
            self.names.append((op,*(arguments if op=='atom' else [self.names[n] for n in arguments])))
        self.tags=self.data['tags']

    def snapshot(self, cut):
        state,*tags=cut
        ring,regs=self.data['states'][state]
        # Anchor the cycle at the same physical port, independently of the local name table.
        anchor=tags[self.tags.index('R')]
        i=next(i for i,(n,_) in enumerate(ring) if n==anchor)
        words=tuple((self.names[n],w) for n,w in ring[i:]+ring[:i])
        registers={self.names[n]:(e,j) for n,e,j in regs}
        return words,registers,tuple(self.names[n] for n in tags)

    def material(self, cut):
        words,regs,owners=self.snapshot(cut)
        return tuple((w,regs.get(n),tuple(i for i,u in enumerate(owners) if n==u)) for n,w in words)


def offset(a,b,pos,delta):
    w,regs,marks=a;v,other,owners=b
    assert w==v and marks==owners
    n=marks[pos];e,j=regs[n]
    assert {**regs,n:(e,j+delta)}==other


def verify(current_path,parent_path):
    new,old=Cuts(current_path),Cuts(parent_path)
    assert new.tags==old.tags==['prev','next','R','L']
    runs=new.data['runs']
    for a,b in zip(runs['LR']['steps'],runs['RL']['steps'],strict=True):
        assert all(a[k]==b[k] for k in ('t','before','I','Q'))
    for order,run in runs.items():
        rows=run['steps']; base=old.data['long'][order]['steps']
        for t in range(46):
            for key in (('before','I','Q') if t<45 else ('before',)):
                for a,b in zip(base[t][key],rows[t][key],strict=True):
                    offset(old.snapshot(a),new.snapshot(b),3,-1)
        for i in (0,1):
            logs=rows[45]['gates'][i]
            assert sorted(b['block'] for b in logs)==[['L'],['R']]
            sides={g['side']:g for b in logs for g in b['gates']}
            assert sides['L']['candidate']==[1,-1] and not sides['L']['eligible']
            assert sides['R']['candidate']==[5,i+2] and sides['R']['eligible']
            for arr,key,size in [(new,'before',8),(new,'I',7),(old,'I',6)]:
                data=rows if arr is new else base
                assert len(arr.snapshot(data[45][key][i])[0])==size
            forward,backward=run['controls']['left_at_45'][2*i:2*i+2]
            for crossed,source,dest,srcrow,dstrow,dj in (
                    (forward,old,new,base[45],rows[45],-1),(backward,new,old,rows[45],base[45],1)):
                assert new.snapshot(crossed['before'])==source.snapshot(srcrow['before'][i])
                offset(new.snapshot(crossed['before']),new.snapshot(crossed['changed']),3,dj)
                assert new.snapshot(crossed['changed'])==dest.snapshot(dstrow['before'][i])
                for key in ('I','Q'):
                    assert new.snapshot(crossed[key])==dest.snapshot(dstrow[key][i])
                (e,j),(ee,jj)=crossed['totals']; assert (ee,jj)==(e,j+dj)
        phases=[tuple(new.material(c) for c in row['before']) for row in rows]
        phases.append(tuple(new.material(c) for c in run['end']))
        period=phases.index(phases[0],1)
        assert len(set(phases[:period]))==period and all(p==phases[i%period] for i,p in enumerate(phases))
        for t,row in enumerate(rows):
            for key in ('before','I','Q'):
                a,b=map(new.snapshot,row[key]);offset(a,b,2,1)
                assert a[2][2]!=a[2][3]
            assert row['Q']==(rows[t+1]['before'] if t+1<len(rows) else run['end'])
        assert rows[0]['before']!=rows[period-1]['Q']
    masked=[]
    for t,row in enumerate(runs['RL']['steps'][:period]):
        gates=[{g['side']:g for block in logs for g in block['gates']} for logs in row['gates']]
        assert ('R' in gates[0])==('R' in gates[1])
        if 'R' in gates[0]:
            (e,j),(f,k)=[g['R']['candidate'] for g in gates]
            if (e>abs(j))!=(f>abs(k)):
                for blocks in runs['LR']['steps'][t]['gates']:
                    z,=[g for block in blocks for g in block['gates'] if g['side']=='L']
                    assert z['candidate'][0]<=abs(z['candidate'][1])
                masked.append(t)
    print(json.dumps(dict(period=period,steps_per_order=len(rows),masked=masked,
                          crossovers_per_order=4),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('trace',type=Path)
    parser.add_argument('parent',type=Path)
    args=parser.parse_args()
    verify(args.trace,args.parent)
