def mirror(s):
    return ((s&5)<<1)|((s&10)>>1)


# Fig. 15, top left -> bottom left -> bottom right -> top right. Other lane z is free.
DR={}
for z in (0,1):
    cycle=[2|8*z,1|4*z,9|4*z,6|8*z]
    DR.update(zip(cycle,cycle[1:]+cycle[:1]))
DL={mirror(x):mirror(y) for x,y in DR.items()}


def collision(w,inverse=False):
    passes=[(DR,-1),(DL,1)]
    if inverse:
        passes=[({v:k for k,v in table.items()},offset) for table,offset in reversed(passes)]
    for table,offset in passes:
        w=tuple((s&~15)|table.get(s&15,s&15) if w[(i+offset)%len(w)]&3==3 else s
                for i,s in enumerate(w))
    return w


