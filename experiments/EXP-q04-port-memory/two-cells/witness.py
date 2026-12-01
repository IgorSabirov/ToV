"""Follow the spectator z of the contact table and record the fate of a named output."""
from contact import DR, DL, mirror
from model import prepare, local_step


def ray_pass(v, lane, mirrored):
    if mirrored:
        moved=ray_pass(mirror(v),mirror(lane),False)
        return mirror(moved) if moved else 0
    if v not in DR:
        return lane
    if v in (2,10):
        return 4
    if v in (1,5):
        return lane
    if v in (9,13):
        return 4 if lane==8 else 8
    return 0 if lane==4 else 8


def witnesses(seed,guard,limit=400,n=96):
    w,tags=prepare(seed,3,3)
    w.update(guard)
    active={}
    log={key:[] for key in 'AB'}
    for t in range(limit):
        z,newtags,out=local_step(w,tags,n)
        for key in list(active):
            x,ray=active[key]
            old=w[x];lane=ray;v=old
            if w.get((x-1)%n,0)&3==3:
                lane=ray_pass(v,lane,False);v=DR.get(v,v)
            if w.get((x+1)%n,0)&3==3:
                if lane:lane=ray_pass(v,lane,True)
                v=DL.get(v,v)
            assert v==out[x]
            if not lane:
                log[key].append([t,x,'absorbed',ray,old,out[x]])
                del active[key]
                continue
            assert v&lane
            if lane!=ray:
                log[key].append([t,x,'turn',ray,lane,old,out[x]])
            pos=(x-1)%n if lane==4 else x
            active[key]=(pos,lane)
            origin=32 if key=='A' else 29
            if pos==origin and x!=origin:
                log[key].append([t+1,pos,'return',lane])
        for key,at,src in [('A',0,32),('B',6,29)]:
            if t==at:
                assert (w[src],out[src])==(9,6)
                active[key]=((src-1)%n,4)
                log[key].append([t,src,'out',4])
        w,tags=z,newtags
    return log
