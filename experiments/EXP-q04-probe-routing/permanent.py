"""Control: leave the two swapped edges in place for D, I and Q on one ring."""
import json
from contextlib import ExitStack
from unittest.mock import patch
from emitter import R, EP, Ring, prepare, base, collision, replace_words


def advance_joint(nodes,tags,station,remove_witness=None):
    words=dict(nodes)
    vals=collision(tuple(v for _,v in nodes))
    out=replace_words(nodes,vals)
    data=dict(out)
    # A single material bit has only one matter successor in D. A clump retains both.
    for k,(n,leg) in tags.items():
        before,after=words[n]&3,data[n]&3
        assert before&leg and before.bit_count()==after.bit_count()
        tags[k]=(n,(leg if after==3 else after))
    assert words[station]&8 and data[station]&8, "Station B2 lost inside observation window"
    used=out
    if remove_witness is not None:
        assert dict(out)[remove_witness]==6
        used=tuple((n,v & ~4 if n==remove_witness else v) for n,v in out)
    mid=R.interact(used,EP)
    amap=base.a_through_I(used,{n:k for k,(n,leg) in tags.items() if leg==1})
    atr={k:n for n,k in amap.items()}
    bports={k:n for k,(n,leg) in tags.items() if leg==2}
    bports["station"]=station
    bm=base.b_through_I(used,bports)
    mi={n:i for i,(n,w) in enumerate(mid)}
    new=R.transport(mid,2)
    follow={k: (new[(mi[atr[k]]-1) % len(new)][0],leg) if leg==1 else (new[mi[bm[k]]][0],leg)
            for k,(_,leg) in tags.items()}
    return new,follow,new[mi[bm["station"]]][0],out,mid


def run(start, q0, remove_witness=False):
    names=base.Names()
    ring,ports,probe=prepare(names,start,8,0,0,False)
    with ExitStack() as stack:
        for attr in ('join','left','right'):
            stack.enter_context(patch.object(R,attr,getattr(names,attr)))
        for _ in range(q0):
            ring,ports,probe=base.advance(ring,ports,probe)
        wire=Ring([2 if i in (0,3,7) else 0 for i in range(23)],{'tx':7,'rx':0},10000,names)
        T,E=ports["6"],wire.mounts["tx"]
        a=next(i for i,(n,_) in enumerate(ring) if n==T)
        e=7;wn=wire.nodes
        joint=ring[a:]+ring[:a]+wn[e+1:]+wn[:e+1]
        tags={'T':(T,2),'E':(E,2),'probe':(probe,1),'wire_rx':(wire.mounts['rx'],2)}
        station=ports['5'];rows=[]
        for dt in range(12):
            words=dict(joint); pos={n:i for i,(n,v) in enumerate(joint)}
            E,T,probe,wrx=[tags[k][0] for k in ('E','T','probe','wire_rx')]
            row=dict(q=q0+dt,directed_E_to_T=(pos[T]-pos[E])%len(joint),E=words[E],T=words[T],
                     station=words[station],probe_at_station=probe==station,probe_leg=tags['probe'][1],
                     probe_at_wire_rx=probe==wrx,wire_rx=words[wrx],N=len(joint))
            joint,tags,station,out,mid=advance_joint(joint,tags,station,E if dt==0 and remove_witness else None)
            row['E_after_D']=dict(out)[E]
            if dt==0:
                mi={n:i for i,(n,_) in enumerate(mid)}
                left=R.left(T)
                U=ring[(a-1)%len(ring)][0]
                expected_joined=R.join(R.right(E),R.left(left))
                expected_own=R.join(R.right(U),R.left(left))
                assert tags['probe'][0]==expected_joined and expected_joined!=expected_own
                row['probe_on_first_Q']='J(E,left(T))'
                row['after_I_E_to_b1_child']=(mi[R.right(T)]-mi[E])%len(mid)
            rows.append(row)
        assert rows[0]['E_after_D']==6 and rows[0]['T']==3
        assert rows[0]['directed_E_to_T']==1 and rows[0]['after_I_E_to_b1_child']==2
        assert rows[7]['wire_rx']==(2 if remove_witness else 6) and not rows[7]['probe_at_station']
        assert rows[8]['probe_at_wire_rx'] and not rows[8]['probe_at_station']
        return rows

if __name__=='__main__':
    print(json.dumps({str(q):{'full':run(s,q),'remove_a2_after_D':run(s,q,True)} for s,q in [(7,607),(39,639)]},indent=2))
