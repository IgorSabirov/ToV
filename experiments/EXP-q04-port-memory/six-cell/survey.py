"""One native ring. Extract local tuples without using them to drive the dynamics."""
import r130_reference as R
from carriers import a_through_I, b_through_I

def trace(g, flags, omit, stop, mark_site=3, shift=0,offset=0, a2_sites=()):
    words=[0]*96
    for pos,word in [(0,12),(mark_site,8),(4,2),(5,8),(6,2)]:
        words[pos]=word
    sites={7+g*j+32*(1-on):j for j,on in enumerate(flags) if j!=omit}
    for pos in sites:
        words[pos]=1
    for i in a2_sites:
        words[i] |= 4
    ring=tuple((('atom',i+offset),word) for i,word in enumerate(words))
    ports={name:ring[i][0] for name,i in [('core',0),('mark',mark_site),('writer',4),('station',5)]}
    tags={ring[i][0]:j for i,j in sites.items()}
    ring=ring[shift:]+ring[:shift]
    for t in range(stop+1):
        order={n:i for i,(n,w) in enumerate(ring)}
        yield t,ring,order,ports,tags
        mid=R.interact(ring,(1,-1))
        local=b_through_I(ring,ports)
        tags_mid=a_through_I(ring,tags)
        ring=R.transport(mid,2)
        where={n:i for i,(n,_) in enumerate(mid)}
        ports={s:ring[where[n]][0] for s,n in local.items()}
        tags={ring[where[n]-1][0]:j for n,j in tags_mid.items()}
