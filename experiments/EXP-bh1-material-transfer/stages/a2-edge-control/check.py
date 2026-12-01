"""Two native steps with an added, reversible nearest-neighbour exchange.
Run with Python 3.11+ from any directory. No third-party packages required.
"""
import ast
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
UP = HERE / "upstream"
r = runpy.run_path(str(UP / "r130_reference.py"))
left, right, join = (r[k] for k in ("left", "right", "join"))
EPS = (1,-1)
HALF = Fraction(1,2)
PATTERNS = {(8,4), (12,0)}


def upstream_defs(filename, names, env):
    # Load only the pinned functions under test, without invoking their unrelated experiment drivers.
    path = UP / filename
    nodes = [n for n in ast.parse(path.read_text()).body
             if isinstance(n,ast.FunctionDef) and n.name in names]
    assert len(nodes) == len(names)
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),"exec"),env)
    return {name:env[name] for name in names}


coord = upstream_defs("q03_counters.py", {"coordinate","anchor"}, {"cache":cache,"HALF":HALF})
coordinate, anchor = coord["coordinate"], coord["anchor"]


def owner(ring, bit):
    (name,) = [u for u,s in ring if s & bit]
    return name


def seam(u,v):
    return join(right(u),left(v))


def populations(words):
    return tuple(sum(bool(s&b) for s in words) for b in (1,2,4,8))


def exchange(s,t):
    return (s & ~4) | (t & 4), (t & ~4) | (s & 4)


def update(ring, mode, mark):
    """The only new rule. On fixed I output update disjoint oriented edges simultaneously."""
    words = [s for _,s in ring]
    log = []
    used = set()
    for i,(u,s) in enumerate(ring):
        j=(i+1)%len(ring)
        v,t=ring[j]
        if (s,t) not in PATTERNS:
            continue
        assert i!=j and not {i,j}.intersection(used)
        used.update((i,j))
        local=coordinate(u,mark)
        if local is not None:
            assert anchor(u,local)==mark
        eligible = coordinate(left(u),mark) is not None
        assert eligible == (local is not None and local < HALF)
        fired=(mode=="words") or (mode=="address" and eligible)
        if fired:
            words[i],words[j]=exchange(s,t)
        log.append(dict(local=str(local) if local is not None else None, fired=fired))
    return tuple((p[0],s) for p,s in zip(ring,words)),log


def simulate(start, mode, mark):
    state=start
    rows=[]
    for _ in range(2):
        before=r["interact"](state,EPS)
        middle,decisions=update(before,mode,mark)
        back,_=update(middle,mode,mark)
        assert r["equal"](back,before)
        assert populations(r["word"](before))==populations(r["word"](middle))==(1,1,1,1)
        state=r["transport"](middle,2)
        rows.append(dict(before=before,middle=middle,after=state,decisions=decisions))
    return rows


def all_receivers(pre, post):
    """Allow at most one addressed nearest-neighbour swap of a2 before the same Q."""
    n=len(pre)
    src=next(i for i,(_,s) in enumerate(pre) if s&4)
    witness=owner(post,8)
    outcomes=[]
    for step in (0,-1,1):
        dest=(src+step)%n
        changed=list(pre)
        if step:
            a,x=pre[src]
            b,y=pre[dest]
            sx,sy=exchange(x,y)
            changed[src],changed[dest]=(a,sx),(b,sy)
        result=r["transport"](tuple(changed),2)
        assert owner(result,8)==witness
        assert owner(result,4)==seam(pre[(dest-1)%n][0],pre[dest][0])
        assert all(a==b and (x^y)&~4==0 for (a,x),(b,y) in zip(post,result))
        outcomes.append(dict(swap_offset=step,receiver=owner(result,4),word=dict(result)[owner(result,4)]))
    assert {x["receiver"] for x in outcomes}==set(dict(post))
    return outcomes


def trial(labels, rotation, x):
    ring=tuple((("atom",i),s) for i,s in zip(labels,(1,2,12)))
    ring=ring[rotation:]+ring[:rotation]
    c=owner(ring,4)
    mark=(c[1],x)
    off=simulate(ring,"off",mark)
    on=simulate(ring,"address",mark)
    direct=simulate(ring,"words",mark)
    y=seam(left(c),right(c))
    k=seam(left(y),right(y))
    assert owner(off[0]["after"],4)==owner(off[0]["after"],8)==y
    assert r["word"](off[0]["after"]).count(12)==1
    assert all((s&3)!=3 for row in off for _,s in row["after"])
    patterns=[r["cyclic"](r["word"](row["before"])) for row in off]
    assert patterns[0]==patterns[1]==(3,8,4)
    assert owner(direct[0]["after"],4)!=y and dict(direct[0]["after"])[y]==8
    assert (not r["equal"](off[0]["after"],on[0]["after"])) == (x<Fraction(1,4))
    if x<Fraction(1,4):
        return
    active=(Fraction(1,4)<=x<Fraction(3,8))
    assert on[1]["decisions"][0]["fired"]==active
    assert owner(on[0]["after"],4)==owner(on[0]["after"],8)==y
    assert r["equal"](on[1]["before"],off[1]["before"])
    pre=off[1]["before"]
    names=[u for u,_ in pre]
    i=names.index(left(y))
    assert names[(i+1)%len(names)]==right(y)
    m=names[i-1]
    target=seam(m,left(y))
    assert owner(off[1]["after"],2)==owner(on[1]["after"],2)==target and target!=k
    assert owner(off[1]["after"],4)==k
    assert owner(on[1]["middle"],4)==(left(y) if active else right(y))
    assert owner(on[1]["after"],4)==(target if active else k)
    assert owner(off[1]["after"],8)==owner(on[1]["after"],8)==k
    for before,after in zip(off[1]["after"],on[1]["after"]):
        assert before[0]==after[0] and before[1]&~4==after[1]&~4
    if x==Fraction(1,3):
        assert [s["decisions"][0]["local"] for s in on]==["2/3","1/3"]
        roles={}
        for name,rows in (("off",off),("address",on)):
            q=dict(rows[1]["after"])
            roles[name]=dict(word_at_K=q[k],word_at_T=q[target],
                             a2_at_T=int(bool(q[target]&4)),b2_at_K=int(bool(q[k]&8)))
        return dict(address=str(x),roles=roles, path=[right(y),left(y),target],
                    longitudinal=k, nearest_neighbour_controls=all_receivers(pre,off[1]["after"]),
                    trials=dict(off=off,address=on,words=direct))


def verify_edge_masks():
    # Source apply_write expects bookkeeping even when mode='always'. This harness tests
    # its bit permutation only. No such bookkeeping is inserted into a BH1 state.
    def state(words,carriers):
        return SimpleNamespace(ring=words,carriers=carriers)
    f=upstream_defs("q10_port_write.py",{"apply_write"},{"native":SimpleNamespace(State=state)})["apply_write"]
    for s,t in product(range(16),repeat=2):
        initial=state((("l",s),("r",t)),{"r":(0,0)})
        for mode in ("always","off"):
            out,prev,did=f(initial,"r",mode)
            assert prev=="l" and did==(mode=="always")
            assert tuple(v for _,v in out.ring)==(exchange(s,t) if did else (s,t))
    return 256


def run():
    matches=verify_edge_masks()
    witness=trial((0,1,2),0,Fraction(1,3))
    for labels in permutations(range(3)):
        for rotation in range(3):
            assert trial(labels,rotation,Fraction(1,3))["roles"]==witness["roles"]
    samples=[Fraction(i,64) for i in range(64)]
    for x in samples:
        trial((0,1,2),0,x)
    return dict(edge_input_pairs=matches,renamings_and_rotations=18,address_grid_size=len(samples),
                ring_step="F=Q I",witness=witness,
                sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(UP.glob("*.py"))})


if __name__=="__main__":
    print(json.dumps(run(),indent=2))

