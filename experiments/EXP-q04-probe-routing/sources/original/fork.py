"""Exact named output and independent material-provenance tests for the Q04 fork."""
import ast
from contextlib import ExitStack
from fractions import Fraction as F
from functools import cache
from itertools import product
import json
from pathlib import Path
from unittest.mock import patch

from permanent import advance_joint
from emitter import EP, R, Ring, apply_D, base, collision, prepare, replace_words
from live import capture

ROOT=Path(__file__).resolve().parent
CANDIDATES=("Q","DQ","RQ","TQ","WQ","XQ","q","IQ","HQ","GQ","gQ","AQ","BQ","CQ",
            "RQTQRTRQ","QXTWDDTWQQ","XWTWDTWQ")


def functions(filename, wanted, env):
    tree=ast.parse((ROOT/"bh1"/filename).read_text())
    selected=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in wanted]
    assert {n.name for n in selected}==set(wanted)
    exec(compile(ast.Module(selected,[]),filename,"exec"),env)
    return env


register=functions("register.py",["direction_swap","cross_swap","flip_from_neighbour"],
                   dict(MAT=1,OUT=8,BACK=4))


def operators():
    # The energy contact uses the same interned named-ring operations as the target.
    shell=functions("port_energy.py",["shell_map"],{})["shell_map"]
    env=functions("add3.py",["pieces","block_step","contact","geometry_interaction"],
                  dict(R=vars(R),LIMIT=12,shell=shell))
    return dict(Q=lambda s:R.transport(s,2), q=lambda s:R.transport(s,2,True),
                D=lambda s:replace_words(s,collision(R.word(s))), I=lambda s:R.interact(s,EP),
                H=lambda s:R.interact(s,(-1,1)),R=R.r2,
                T=register["direction_swap"],W=register["cross_swap"],X=register["flip_from_neighbour"],
                G=lambda s:env["geometry_interaction"](s,0),g=lambda s:env["geometry_interaction"](s,1),
                A=lambda s:env["contact"](s,"first"),B=lambda s:env["contact"](s,"middle"),
                C=lambda s:env["contact"](s,"last"))


def seam(l,r):
    return R.join(R.right(l),R.left(r))


def splice(main,t,wire,e):
    i=next(i for i,(n,_) in enumerate(main) if n==t)
    j=next(j for j,(n,_) in enumerate(wire) if n==e)
    return main[i:]+main[:i]+wire[j+1:]+wire[:j+1]


def neighbours(ring,n):
    rows=[x for x,_ in ring]
    i=rows.index(n)
    return rows[i-1],rows[(i+1)%len(rows)]


def marks_on(names,groups,marks,goal):
    # Q03 piecewise-affine material addresses evaluated on interned name terms.
    def anchor(n,x):
        t,*v=names.keys[n]
        if t=="atom":return v[0],x
        if t=="v":
            return anchor(v[0],2*x) if x<F(1,2) else anchor(v[1],2*x-1)
        return anchor(v[0],(x+int(t=="r"))/2)

    @cache
    def locate(n,m):
        t,*v=names.keys[n]
        if t=="atom":return m[1] if m[0]==v[0] else None
        if t=="v":
            a,b=locate(v[0],m),locate(v[1],m)
            assert a is None or b is None
            if a is not None:return a/2
            return None if b is None else (1+b)/2
        x=locate(v[0],m)
        if x is None or (x>=F(1,2))!=(t=="r"):return None
        return 2*x-int(t=="r")

    points=[anchor(n,x) for n,x in marks]
    assert len(set(points))==4
    assert [locate(goal,m) is not None for m in points]==[True,False,True,False]
    def order(rings):
        locations=[]
        for j,m in enumerate(points):
            found=[(g,i,x,j) for g,ring in enumerate(rings) for i,(n,_) in enumerate(ring)
                   if (x:=locate(n,m)) is not None]
            assert len(found)==1
            locations.extend(found)
        return [a[-1] for a in sorted(locations)]
    def certificate(ring):
        seq=order([ring])
        j=seq.index(0)
        assert seq[j:]+seq[:j]==[0,1,2,3]
        assert goal not in dict(ring)
    certificate(groups)
    return certificate,[[a,str(b)] for a,b in points]


def read(output, addresses):
    state={n:v for group in output for n,v in group}
    return {k:state.get(n) for k,n in addresses.items()}


def trace(start,q,wire_len=23,rename=0,shift=0, detailed=False, actual=None):
    names=actual["names"] if actual else base.Names()
    src,ports,probe=prepare(names,start,8,rename,shift,False)
    with ExitStack() as stack:
        for a in ("left","right","join"):
            stack.enter_context(patch.object(R,a,getattr(names,a)))
        for _ in range(q):
            src,ports,probe=base.advance(src,ports,probe)
        t=ports["6"]
        assert probe==t and dict(src)[t]==3
        if actual:
            assert (src,t)==(actual["main"],actual["source"])
            wire=actual["wire"]
            e=wire.mounts["tx"]
        else:
            wire=Ring([2 if i in (0,3,7) else 0 for i in range(wire_len)],
                      {"E":7},10000+rename,names)
            e=wire.mounts["E"]
        u=neighbours(src,t)[0]
        p,v=neighbours(wire.nodes,e)
        l,r=R.left(t),R.right(t)
        addrs=dict(main=seam(u,l), diverted=seam(e,l), witness=seam(p,e))
        assert len(set(addrs.values()))==3
        sources=[(u,F(2,3)),(e,F(1,3)),(l,F(1,3)),(r,F(2,3))]
        # controls: independent rings throughout; joint D then independent I,Q.
        modes={}
        for mode,dcontact,single in (("separate",False,False),("two_graphs",True,False),
                                      ("permanent",True,True)):
            main,lead=apply_D(src,t,wire.nodes,e,dcontact)
            pre=[splice(main,t,lead,e)] if single else [main,lead]
            mid=[R.interact(g,EP) for g in pre]
            after=[R.transport(g,2) for g in mid]
            val=read(after,addrs)
            assert val["witness"] is not None and bool(val["witness"]&4)==dcontact
            assert (val["main"] is None)==single and (val["diverted"] is None)!=single
            assert val["diverted" if single else "main"]&1
            modes[mode]=val
        assert neighbours(mid[0],l)[0]==e and neighbours(mid[0],e)[0]==p
        assert dict(mid[0])[e]==6 and dict(mid[0])[l]==1
        cert,points=marks_on(names,mid[0],sources,addrs["main"])
        tests={}; ops=operators()
        own=[R.interact(s,EP) for s in (main,lead)]
        def cut(g,a,b):
            return tuple((n,v & ~1 if n==l and not a else v & ~4 if n==e and not b else v) for n,v in g)
        own_table={}
        for a,b in product((0,1),repeat=2):
            rs=[R.transport(cut(g,a,b),2) for g in own]
            x=read(rs,addrs)
            assert x["main"]&1==a and (x["witness"]>>2)&1==b and x["diverted"] is None
            own_table[f"{a}{b}"]=x
        for program in CANDIDATES:
            tests[program]={}
            for a,b in product((0,1),repeat=2):
                g=cut(mid[0],a,b)
                for op in program:
                    g=ops[op](g)
                    cert(g)
                x=read([g],addrs)
                tests[program][f"{a}{b}"]=x
                if program=="Q":
                    assert x["diverted"]&1==a and (x["witness"]>>2)&1==b
        # Exact oriented pairings: in/out half-edges on the two non-overlapping edges after I.
        native={ex:neighbours(mid[0],ex)[1] for ex in (u,e)}
        assert native=={u:v,e:l}
        assert {ex:neighbours(g,ex)[1] for g in own for ex in (u,e) if ex in dict(g)}=={u:l,e:v}
        # Frozen snapshot check of a single material opening, as in BH1: payload origin matters.
        receiver_source=neighbours(mid[0],r)[1]
        original=mid[0]; changed=ops['D'](original)
        assert r in dict(changed) and receiver_source in dict(changed)
        report=dict(start=start,q=q,wire_nodes=wire_len,rename=rename,rotation=shift,marks=points,
                    wire_history="from_launch" if actual else "attached_at_target",
                    baseline=modes,candidates=len(CANDIDATES),settings=4,
                    exact_native_successes=sum(any(x['main'] is not None for x in table.values()) for table in tests.values()),
                    readout=dict(right_child_before=dict(original)[r],successor_word_after_D=dict(changed)[receiver_source]))
        if detailed:
            report.update(permanent_truth_tables=tests,separate_after_D_truth=own_table)
        return report


def full_permanent(start,stop=1100):
    names=base.Names()
    src,ports,probe=prepare(names,start,8,0,0,False)
    with ExitStack() as stack:
        for a in ("left","right","join"):
            stack.enter_context(patch.object(R,a,getattr(names,a)))
        wire=Ring([2 if i in (0,3,7) else 0 for i in range(23)],{"E":7,"rx":0},10000,names)
        t,e=ports['6'],wire.mounts['E']
        g=splice(src,t,wire.nodes,e)
        tags=dict(probe=(probe,1),T=(t,2),E=(e,2),wrx=(wire.mounts['rx'],2))
        b=ports["5"]; hits=[]; coinc=[]; tx=[]
        for q in range(stop+1):
            w=dict(g)
            probe,leg=tags['probe']
            if probe==b and leg==1:
                hits.append(q)
                if w[tags['wrx'][0]]&4:coinc.append(q)
            if w[tags['T'][0]]==3:tx.append(q)
            if q<stop:g,tags,b,_,_=advance_joint(g,tags,b)
        assert hits==[24+start-7] and coinc==[] and tx==[1+start-7]
        return dict(start=start,stop=stop,probe_at_material_station=hits,
                    simultaneous_wire_A2=coinc,source_T_word_3=tx)


def main():
    rows=[trace(s,607+s-7,ln,detailed=(ln==23 and s in (7,39)))
          for s in (7,39,13,24,52) for ln in (9,11,23,47)]
    rows.extend(trace(s,607+s-7,23,rename=301,shift=41) for s in (7,39))
    rows.extend(trace(s,607+s-7,detailed=True,actual=capture(s)) for s in (7,39))
    assert len(rows)==24 and all(r['exact_native_successes']==0 for r in rows)
    print(json.dumps(dict(snapshots=rows,permanent_from_launch=[full_permanent(s) for s in (7,39)],
                          programs=CANDIDATES,settings_per_program=4),indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
