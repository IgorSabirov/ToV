"""Coordinate-only verification. No BH1 imports; local bits and rational material points."""
import json
from fractions import Fraction as F
from pathlib import Path

H=F(1,2)
def merge(v,w):
    return (v[0]|w[0],
            {**{m:p/2 for m,p in v[1].items()},**{m:(1+p)/2 for m,p in w[1].items()}})
def split(v):
    w,points=v
    bits=(1,2) if w==3 else (8,4)
    return [(bits[0],{m:2*p for m,p in points.items() if p<H}),
            (bits[1],{m:2*p-1 for m,p in points.items() if p>=H})]
def geometry(x):
    pairs={(1,2),(8,4)}
    if len(x)>1 and (x[-1][0],x[0][0]) in pairs:
        x=x[-1:]+x[:-1]
    out=[];j=0
    while j<len(x):
        v=x[j]
        if j+1<len(x) and (v[0],x[j+1][0]) in pairs:
            out.append(merge(v,x[j+1]));j+=2
        elif v[0] in (3,12):
            out.extend(split(v));j+=1
        else:out.append(v);j+=1
    return out
def Q(x):
    y=[]
    for i,((w,points),(v,others)) in enumerate(zip(x,x[1:]+x[:1])):
        y.append(((w&10)|(v&5),{**{m:p-H for m,p in points.items() if p>=H},
                                **{m:p+H for m,p in others.items() if p<H}}))
    return y
def D(x):
    for shift,cycles in ((-1,((2,1,9,6),(10,5,13,14))),
                         (1,((1,2,6,9),(5,10,14,13)))):
        changes={a:b for seq in cycles for a,b in zip(seq,seq[1:]+seq[:1])}
        x=[(changes.get(w,w) if (x[(j+shift)%len(x)][0]&3)==3 else w,marks)
           for j,(w,marks) in enumerate(x)]
    return x
def where(x,mark):
    j,=[i for i,(_,marks) in enumerate(x) if mark in marks]
    return j
def clear(x,i,mask):
    w,marks=x[i];x[i]=(w&~mask,marks)
def simulate(n,mode):
    initial=[1,2,0,int(mode!='no_aux')]+[0]*(n-5)+[12]
    x=[(v,{}) for v in initial]
    x[-1][1].update(center=H,reader=F(7,8),gate=F(5,16))
    x[3][1]['old']=F(1,8)
    x[n//2+1][1]['new']=F(7,8)
    log=[]
    for t in range(1,n):
        x=geometry(x);size=len(x)
        if mode=='reader_off' and t==2:clear(x,where(x,'reader'),2)
        x=D(x);u=where(x,'old')
        old=int(mode!='old_inlet_off' and (x[u][0]&9)==9)
        if old:clear(x,u,1)
        if t==2 and mode=='signal_off':clear(x,u,8)
        x=Q(x)
        if t==2 and mode=='source_off':clear(x,where(x,'center'),4)
        j=(where(x,'gate')+1)%len(x)
        removed=int(mode!='release_off' and bool(x[j][0]&8))
        if removed:clear(x,j,8)
        p=where(x,'new');s=(p+1)%len(x)
        before=x[p][0];sender=x[s][0]
        if mode=='W_off':
            enc=before
        else:
            enc=(before&10)|((x[p-1][0]&1)<<2)|((sender&4)>>2)
        receipt=int(mode!='new_inlet_off' and (enc&9)==9)
        if receipt:clear(x,p if mode=='W_off' else s,1 if mode=='W_off' else 4)
        log.append(dict(t=t,after_I_size=size,old_device=old,removed_b2=removed,
                        P_before=before,P_successor_before=sender,P_after_W=enc,O0=receipt,O1=receipt))
    return log

def main():
    archived=json.loads(Path(__file__).with_name('results.json').read_bytes())['measurements']
    rows=matched=0
    for key,modes in archived.items():
        for mode,result in modes.items():
            trace=simulate(int(key),mode)
            assert trace==result['trace'];matched+=1;rows+=len(trace)
    extra=[]
    for n in range(17,65):
        log=simulate(n,'on')
        assert [s['t'] for s in log if s['O1']]==[n-2]
        assert [s['t'] for s in log if s['removed_b2']]==[2]
        extra.append([n,n-2])
    print(json.dumps(dict(matched_named_runs=matched,matched_cuts=rows,
                          coordinate_only_additional_sizes=extra),indent=2))
if __name__=='__main__':main()
