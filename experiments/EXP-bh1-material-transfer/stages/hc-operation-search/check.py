"""BH1 donor test. Run with Python 3.11+; uses the exact function bodies in upstream/."""
import ast
import cmath
import hashlib
import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from pathlib import Path
from types import SimpleNamespace

BASE = Path(__file__).resolve().parent / "upstream"
BLOBS = {
    "add3": "4074f734e803268c7e7fed76e0da39fc86966f82",
    "r130": "f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951",
    "q03": "9a5f7dc9babef141402d27ff2f211119ab9fc484",
    "cell": "6c92520eb2342703eaf91ccbcd78282f4ef7aa92",
    "trigger": "97dc88ad908e87d57ddb9bcf99e6baeb741a0899",
    "phase": "df5b2dae88a660c3fe87af9c8e41d3ca1ca5dfec",
    "register": "69e0cf865aaaf1dbf9bf5ba21bc47e467c9b2c0a",
}


def source(key):
    raw = (BASE / (key + ".py")).read_bytes()
    assert hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() == BLOBS[key]
    return raw


def functions(key, names, **dependencies):
    names = names.split()
    out = dependencies.copy()
    nodes = [n for n in ast.parse(source(key)).body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert len(nodes) == len(names)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), key, "exec"), out)
    return SimpleNamespace(**{name: out[name] for name in names})


R = functions("r130", "left right join named canonical equal word transport interact forward backward")
Q = functions("q03", "anchor coordinate hosts contact", cache=cache, HALF=F(1, 2))
trigger = functions("trigger", "seed reporter_neighbour", add=R)
E = (1, -1)
C = functions("cell", "cycle local_step undo", add=R, trigger=trigger, EPS=E)
W = functions("register", "cross_swap", MAT=1, BACK=4)
phase = functions("phase", "phases_at_sites", cmath=cmath)
orbit = C.cycle()


def owner(ring, bit):
    u, = [n for n, w in ring if w & bit]
    return u


def count(ring, bit):
    return sum(bool(w & bit) for _, w in ring)


def frame(u, v):
    return R.join(R.right(u), R.left(v))


def first_frames(names, offset):
    seed = tuple((("atom", i), w) for i, w in zip(names, (1, 2, 12)))
    state = seed[offset:] + seed[:offset]
    frames = [state]
    for _ in range(2):
        half = R.interact(frames[-1], E)
        frames += [half, R.transport(half, 2)]
    return frames


def test_cell(host):
    statuses = []
    for idx, cell in enumerate(orbit):
        on_host, on_cell = C.local_step(host, cell, True)
        off_host, off_cell = C.local_step(host, cell, False)
        assert R.equal(on_host, off_host) and R.equal(on_host, R.forward(host, E))
        assert R.equal(off_cell, orbit[(idx+1) % 4])
        assert R.equal(on_cell, orbit[(idx+1+int(trigger.reporter_neighbour(host)==(9,4))) % 4])
        for connected, out in [(True,(on_host,on_cell)), (False,(off_host,off_cell))]:
            restored = C.undo(*out, connected)
            assert all(R.equal(a,b) for a,b in zip(restored,(host,cell)))
            assert count(out[0],4)==1 and count(out[1],4)==0
        statuses.append(int(not R.equal(on_cell, off_cell)))
    return statuses


def hit(ring, mark, enabled=True):
    changed,(caught,) = Q.contact(ring, (mark,), (4,), (enabled,), False)
    assert count(changed,4) + caught == count(ring,4)
    assert [u for u,_ in changed] == [u for u,_ in ring]
    assert all((w^s) & ~4 == 0 for (_,s),(_,w) in zip(ring, changed))
    return caught


def record_grid(frames, names):
    totals = {}
    for label, pair in (("I",(1,3)),("Q",(2,4))):
        counts = Counter()
        for atom in names:
            for k in range(64):
                x = F(k,64)
                mark=(atom,x)
                observed = tuple(hit(frames[i],mark) for i in pair)
                limit=( (F(1,2),F(1)), (F(1,2),F(3,4)) ) if label=="I" else (
                    (F(1,4),F(3,4)), (F(3,8),F(5,8)))
                assert observed == tuple(int(atom==names[2] and lo<=x<hi) for lo,hi in limit)
                assert not hit(frames[pair[0]],mark,False)
                counts[''.join(map(str,observed))]+=1
        totals[label]={j:counts[j] for j in ('00','10','11','01')}
    return totals


def nested(names):
    state=first_frames(names,0)[0]
    root=owner(state,4)
    atom=names[2]
    rows=[]
    for j in range(1,9):
        half=R.interact(state,E)
        fresh=R.transport(half,2)
        u=owner(half,4)
        assert u==R.right(root) and owner(half,8)==R.left(root)
        new=owner(fresh,4)
        assert new==owner(fresh,8)==frame(R.left(root),R.right(root))
        lo1,hi1=F(1,2),F(1,2)+F(1,2**j)
        lo2,hi2=F(1,2)-F(1,2**(j+1)),F(1,2)+F(1,2**(j+1))
        for obj,lo,hi in ((u,lo1,hi1),(new,lo2,hi2)):
            for x in {lo,hi,(lo+hi)/2,lo-F(1,1024),hi-F(1,1024)}:
                if not 0<=x<1:continue
                c=Q.coordinate(obj,(atom,x))
                assert (c is not None)==(lo<=x<hi)
                if c is not None:assert c==(x-lo)/(hi-lo)
        rows.append([j,[str(lo1),str(hi1)],[str(lo2),str(hi2)]])
        state,root=fresh,new
    return rows


def trace_swap(half):
    src=owner(half,4)
    index=[u for u,_ in half].index(src)
    dest=half[(index-1)%len(half)][0]
    emptied=tuple((u,w&~4 if u==src else w) for u,w in half)
    def delta(left,right):
        return [(u,w^v) for (u,w),(n,v) in zip(left,right,strict=True) if w!=v and u==n]
    full,blank=W.cross_swap(half),W.cross_swap(emptied)
    assert delta(full,blank)==[(dest,1)]
    assert R.equal(W.cross_swap(full),half)
    assert all((s^w)&10==0 for (_,s),(_,w) in zip(half,full))
    y,z=R.transport(full,2),R.transport(blank,2)
    next_dest=frame(half[(index-2)%len(half)][0],dest)
    assert delta(y,z)==[(next_dest,1)]
    return {"tag_before":4,"tag_after":1,"output_offset":-1,"next_Q_tag":1,
            "a2_from_original_a1":count(full,4),"b2_at_native_Q_seam":owner(y,8)==owner(R.transport(half,2),8)}


def fixed_writer(names, offset):
    frames=first_frames(names,offset)
    mark=(names[2],F(7,8))
    unused=(names[0],F(1,3))
    state=frames[0]
    log=[]
    for j in (1,2):
        half=R.interact(state,E)
        assert R.equal(half, frames[2*j-1])
        port,=Q.hosts(half,(mark,))
        src=owner(half,4)
        new,(made,_) = Q.contact(half,(mark,unused),(4,8),(True,False),True)
        next_ring=R.transport(new,2)
        raw=R.transport(half,2)
        assert owner(next_ring,8)==owner(raw,8)
        assert count(next_ring,4)==1+made
        if j==1:
            assert R.equal(next_ring,frames[2]) and src==port and not made
        else:
            idx=[u for u,_ in half].index(port)
            assert half[(idx-1)%len(half)][0]==src
            tip=frame(src,port)
            inner=owner(raw,4)
            assert tip!=inner and dict(next_ring)[inner]&4 and dict(next_ring)[tip]&4
            empty=tuple((u,w&~4) for u,w in half)
            ctrl,got=Q.contact(empty,(mark,unused),(4,8),(True,False),True)
            detached=R.transport(ctrl,2)
            assert got==[1,0] and owner(detached,4)==tip
            disabled,got=Q.contact(half,(mark,unused),(4,8),(False,False),True)
            assert got==[0,0] and R.equal(R.transport(disabled,2),raw)
        log.append({'word_before':dict(half)[port],'emitted':made,'a2_at_next_Q':count(next_ring,4)})
        state=next_ring
    return {'steps':log,'target_with_source_emptied':1,'tagged_source_delta_at_target':0,
            'tagged_source_delta_at_longitudinal_seam':1}


def three_lane_check():
    # Evaluate the archived table constructors as well as the three functions using them.
    tree=ast.parse(source("add3"))
    names={"mirror","collision","geometry_interaction"}
    nodes=[n for n in tree.body if (isinstance(n,ast.FunctionDef) and n.name in names)
           or (isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in {"DR","DL"} for t in n.targets))
           or (isinstance(n,ast.For) and isinstance(n.target,ast.Name) and n.target.id=="z")]
    env={"R":{k:getattr(R,k) for k in ("left","right","join")}}
    exec(compile(ast.Module(body=nodes,type_ignores=[]),"add3","exec"),env)
    assert len(env["DR"])==len(env["DL"])==8
    def go(ring,pad):
        words=env["collision"](R.word(ring))
        d=tuple((u,w) for (u,_),w in zip(ring,words,strict=True))
        geom=env["geometry_interaction"](d,pad)
        return d,geom,R.transport(geom,3)
    totals=0
    for w in product(range(16),repeat=3):
        ring=R.named(w)
        for pad in (0,1):
            d,g,y=go(ring,pad)
            assert R.equal(d,g) and all(not s&48 for _,s in y)
            totals+=1
    f=first_frames((0,1,2),0)
    for half in (f[1],f[3]):
        for pad in (0,1):
            d,g,y=go(half,pad)
            assert R.equal(half,d) and R.equal(d,g)
            assert R.equal(y,R.transport(half,2))
    before=(0,0,16,32,0,0)
    blocked=(0,4,16,32,0,0)
    results={}
    for p in (0,1):
        rows=[]
        for w in (before,blocked):
            d,g,y=go(R.named(w),p)
            assert R.word(d)==w
            assert count(y,16)==count(y,32)==1
            rows.append({"after_I3":R.word(g),"length":len(y),"populations":[count(y,b) for b in (4,16,32)]})
        assert [r["length"] for r in rows]==([5,5] if p==0 else [5,6])
        results[str(p)]=rows
    return {"empty_lane_cases":totals,"positive_control":results}


def run():
    frames=first_frames((0,1,2),0)
    actual=[test_cell(f) for f in frames[::2]]
    active=test_cell(trigger.seed(8,1,0))
    assert actual==[[0]*4]*3 and active==[1]*4
    donor_phase=[]
    for f in frames:
        amp=phase.phases_at_sites(f,cmath.pi/2)
        donor_phase.append([round(amp.real),round(amp.imag)])
    assert donor_phase==[[0,1],[1,0],[0,1],[1,0],[0,1]]
    grid=record_grid(frames,(0,1,2))
    for labels in permutations(range(3)):
        for offset in range(3):
            f=first_frames(labels,offset)
            assert record_grid(f,labels)==grid
            assert trace_swap(f[3])==trace_swap(frames[3])
            assert fixed_writer(labels,offset)==fixed_writer((0,1,2),0)
    material=[]
    for x in [F(1,3),F(5,8),F(7,8)]:
        mark=(2,x)
        records=[]
        for f in [frames[1],frames[3]]:
            u,=Q.hosts(f,(mark,))
            records.append([dict(f)[u],str(Q.coordinate(u,mark)),hit(f,mark)])
        material.append([str(x),records])
    return dict(source_blobs=BLOBS,third_lane=three_lane_check(),guard_full=[trigger.reporter_neighbour(f) for f in frames[::2]],
                guard_half_diagnostic=[trigger.reporter_neighbour(f) for f in frames[1::2]],
                q06_cell_changes=actual,positive_control_changes=active,phase_at_frames=donor_phase,
                q03_counts=grid,selected_points=material,supports=nested((0,1,2)),
                fixed_q03_writer=fixed_writer((0,1,2),0),cross_swap=trace_swap(frames[3]),renaming_rotation_cases=18)


if __name__=="__main__":
    print(json.dumps(run(),indent=2,ensure_ascii=False))
