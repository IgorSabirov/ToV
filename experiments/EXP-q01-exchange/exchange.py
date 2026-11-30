"""Reversible collective contact on existing ToV port bits and recoil coordinates."""
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'EXP-contact-recoil'))
import model as old

R=old.R
ledger=old.ARCHIVE['ledger']
WORDS=('111111221212222222112121','111112111121222221222212')


def slots(ring):
    """Canonical port identities on I: expanding 3 into 1,2 gives the same cycle."""
    out={}
    sequence=[]
    for i,(name,s) in enumerate(ring):
        m=s&3
        if m&1:
            key=(1,R['left'](name) if m==3 else name)
            out[key]=i
            sequence.append(key)
        if m&2:
            key=(2,R['right'](name) if m==3 else name)
            out[key]=i
            sequence.append(key)
    return out,sequence


def active(ring, index):
    return int(all(ring[(index+j)%len(ring)][1]&1 for j in range(4)))


def step_i(state, odd='minus'):
    ring=state.ring
    bare=tuple((u,s&3) for u,s in ring)
    nxt=R['interact'](bare,(1,))
    inport,sequence=slots(bare)
    outport,_=slots(nxt)
    assert inport.keys()==outport.keys()
    for _,s in ring:
        if (s>>2)&~s&3:
            raise ValueError('This domain binds each radiation mode to its corresponding matter port')
    signs=[]
    for key in sequence:
        if key[0]==1:
            i=inport[key]
            j=outport[key]
            # For the a-owner only, a pair->3 removes one site, 3->pair adds one.
            topology=int(nxt[j][1]==3)-int(bare[i][1]==3)
            signs.append(topology+active(bare,i)-active(nxt,j))
    q=sum(signs)
    log={'work':q,'accepted':False}
    def reject(reason):
        log['reason']=reason
        return state,log
    if not state.carriers or not any(k[0]==1 for k in sequence):
        return reject('missing matter port')
    max_e=max(e for e,p in state.carriers.values())
    biggest=[u for u,(e,p) in state.carriers.items() if e==max_e]
    if len(biggest)!=1:
        return reject('ambiguous carrier')
    name=biggest[0]
    key_b=next(k for k in sequence if k[0]==2 and ring[inport[k]][0]==name)
    pivot=sequence.index(key_b)
    key_a=next(sequence[(pivot-j)%len(sequence)] for j in range(1,len(sequence)+1)
               if sequence[(pivot-j)%len(sequence)][0]==1)
    photons={k:int(bool(ring[i][1]&(4*k[0]))) for k,i in inport.items()}
    if abs(q)>2:
        return reject('two-port capacity')
    keys=([key_a,key_b] if abs(q)==2 else
          [key_b if odd=='minus' else key_a] if abs(q)==1 else [])
    sign=(q>0)-(q<0)
    if any(photons[k]!=(0 if sign>0 else 1) for k in keys):
        return reject('occupied or empty port')
    e,p=state.carriers[name]
    dp=sign*sum(1 if k[0]==1 else -1 for k in keys)
    enew,pnew=e-q,p-dp
    if enew<=abs(pnew):
        return reject('non-timelike recoil')
    if any(enew<=other_e for other,(other_e,_) in state.carriers.items() if other!=name):
        return reject('carrier no longer unique')
    for k in keys:
        photons[k]+=sign
    labels=[s for _,s in nxt]
    carried={}
    for k,j in outport.items():
        labels[j]|=4*k[0]*photons[k]
        if k[0]==2:
            oldname=ring[inport[k]][0]
            carried[nxt[j][0]]=(enew,pnew) if k==key_b else state.carriers[oldname]
    result=old.State(tuple((u,s) for (u,_),s in zip(nxt,labels)),carried)
    log.update(accepted=True,reason='ok',before=[e,p],after=[enew,pnew],radiation_momentum_change=dp)
    return result,log


def forward(state,odd='minus'):
    after,log=step_i(state,odd)
    return old.transport(after),log


def backward(state,odd='minus'):
    prior=old.transport(state,inverse=True)
    return step_i(prior,odd)[0]


def prepare(word,index=0,energy=None,negative_bits=(),positive_bits=()):
    ring=R['named'](word)
    bs=[u for u,s in ring if s&2]
    total=len(ring)+ledger['n4'](word)
    if not bs:
        raise ValueError('at least one b1')
    order=bs[index:]+bs[:index]
    if energy is None:
        energy=total-len(bs)+1
    rem=total-energy
    if len(bs)==1:
        assert rem==0
        rest=[]
    else:
        base,extra=divmod(rem,len(bs)-1)
        rest=[base+int(i<extra) for i in range(len(bs)-1)]
    carried={u:(e,0) for u,e in zip(order,[energy]+rest)}
    decorated=tuple((u,s|(8 if i in negative_bits else 0)|(4 if i in positive_bits else 0))
                    for i,(u,s) in enumerate(ring))
    return old.State(decorated,carried)


def projection(ring):
    return tuple((u,s&3) for u,s in ring)


def read(state):
    w=R['word'](state.ring)
    plus=sum(bool(s&4) for s in w)
    minus=sum(bool(s&8) for s in w)
    e,p=max(state.carriers.values())
    return dict(L=len(w),N4=ledger['n4'](w),plus=plus,minus=minus,recoil=[e,p],
                total_EP=state.totals(),port_positions=[[i,s>>2] for i,s in enumerate(w) if s>>2])
