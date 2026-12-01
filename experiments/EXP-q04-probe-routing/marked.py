"""Two material B2 marks, followed from Q0, with an anonymous endpoint reader."""
from contextlib import ExitStack
import json
import random
from unittest.mock import patch

import emitter
from emitter import R, base
from judge import read_contact
from routing import read_material_pairs
from two_contacts import clone_fixture, components, native_frames


def flight(start, marks, port_enabled):
    names = base.Names()
    target = {7:607,39:639}[start]
    raw_ring, raw_D = emitter.Ring, emitter.apply_D
    rings, snap = [], {}
    n = 0
    checked = []

    def check(wire):
        assert sum(bool(w&8) for _,w in wire.nodes) == len(marks)
        for offset in marks:
            assert dict(wire.nodes)[wire.mounts[f"mark{offset}"]]&8

    class WatchedRing(raw_ring):
        def __init__(self,words,mounts,origin,names):
            words,mounts = list(words),dict(mounts)
            if "tx" in mounts:
                for offset in marks:
                    pos = (mounts["tx"]+offset)%len(words)
                    mounts[f"mark{offset}"] = pos
                    words[pos] |= 8
            super().__init__(words,mounts,origin,names)
            rings.append(self)
            if "tx" in self.mounts:
                check(self)

        def step(self,observe=None):
            super().step(observe)
            if "tx" in self.mounts:
                check(self)
                checked.append(1)

    class Done(Exception):
        pass

    def tap(main,t,lead,e,joint):
        nonlocal n
        if n == target:
            wire,act = rings
            assert joint and wire.nodes==lead and wire.mounts["tx"]==e
            assert dict(main)[t]==3 and dict(lead)[e]==(2 if port_enabled else 0)
            assert len(checked)==target
            snap.update(names=names,main=main,source=t,wire=wire,actuator=act)
            raise Done
        n+=1
        return raw_D(main,t,lead,e,joint)

    with (patch.object(emitter.base,"Names",return_value=names),
          patch.object(emitter,"Ring",WatchedRing), patch.object(emitter,"apply_D",tap)):
        try:
            emitter.run(start,b_leg=port_enabled,stop=target)
        except Done:
            pass
    assert snap
    return snap


def signature(sample, drop=()):
    # Compare exact name DAGs independently of numeric interning in different histories.
    names = sample["names"]
    translated = {}
    import hashlib
    for i,(kind,*items) in enumerate(names.keys):
        args = [str(items[0])] if kind=="atom" else [translated[c] for c in items]
        translated[i] = hashlib.sha256((kind+"("+",".join(args)+")").encode()).hexdigest()
    main,wire = sample["main"],sample["wire"]
    clip = {}
    for port,bit in drop:
        node = wire.mounts[port]
        clip[node] = clip.get(node,0)|bit
    return ([(translated[n],w) for n,w in main],
            [(translated[n],w & ~clip.get(n,0)) for n,w in wire.nodes],
            translated[sample["source"]],translated[wire.mounts["tx"]])


def row(start, size, seed, common, treatment, missing, names, copies):
    with ExitStack() as stack:
        for a in ("left","right","join"):
            stack.enter_context(patch.object(R,a,getattr(names,a)))
        actual_copies = []
        for i,(ring,g,bridge) in enumerate(copies):
            if i in missing:
                ring = tuple((n,w & ~8 if n==g["V"] else w) for n,w in ring)
            actual_copies.append((ring,g,bridge))
        goals,words,edges,born,present = native_frames(actual_copies,treatment,common)
        private = list(words)
        random.Random(seed+129982).shuffle(private)
        opaque = {n:i for i,n in enumerate(private)}
        graph = tuple(opaque[edges[n]] for n in private)
        public = tuple(words[n] for n in private)
        targets = read_material_pairs(public,graph)
        found = {private[e]:(private[u] if u is not None else None) for e,u in targets.items()}
        assert found=={g["E"]:(None if i in missing else g["U"]) for i,g in enumerate(goals)}
        answers = {}
        for policy in ("native","split","signal"):
            assigned = list(graph)
            for e,u in targets.items():
                if u is None or policy=="native" or (policy=="signal" and not public[e]&4):
                    continue
                assigned[e],assigned[u] = assigned[u],assigned[e]
            selected = {n:private[assigned[i]] for i,n in enumerate(private)}
            out = dict(entry for r in components(words,selected) for entry in R.transport(r,2))
            readings = [read_contact(i,goals,selected,out,born[i],present[i]) for i in (0,1)]
            assert not any(o["mixed"] for o in readings)
            expected = [i not in missing and (policy=="split" or policy=="signal" and present[i]) for i in (0,1)]
            assert [o["own_pair"] for o in readings] == expected
            assert [o["own_probe"] for o in readings] == expected
            answers[policy] = readings
    return dict(start=start,line=size,seed=seed,common=common,modes=treatment,missing=missing,
                far_read=[i not in missing for i in (0,1)],result=answers)


def simulate():
    rows = []
    histories = []
    for s in (7,39):
        snap = flight(s,(1,2),True)
        for marks in ((1,2),(2,),()):
            sample = snap if marks==(1,2) else flight(s,marks,True)
            drop = [(f"mark{offset}",8) for offset in (1,2) if offset not in marks]
            assert signature(snap,drop)==signature(sample)
            quiet = flight(s,marks,False)
            assert signature(sample,[("tx",2)]) == signature(quiet)
            histories.append(dict(start=s,marks=marks,quiet_from_Q0_matches=True,
                                  observed_transfers=607+s-7))
        for size in (23,9,11,47):
            for seed in (11,43,97):
                names,copies=clone_fixture(snap,size,seed,mark_new_line=True)
                for common in (False,True):
                    for treatment in (("active","vacant"),("vacant","active"),("active","drain"),("drain","active")):
                        for missing in ((),(0,),(1,)):
                            rows.append(row(s,size,seed,common,treatment,missing,names,copies))
    return histories,rows


if __name__ == "__main__":
    import sys
    histories,rows=simulate()
    intact=[r for r in rows if not r["missing"]]
    damaged=[r for r in rows if r["missing"]]
    result = dict(histories=histories, preparations=len(rows), intact=len(intact), damaged=len(damaged),
                  intact_correct_addresses=sum(sum(r["far_read"]) for r in intact),
                  damaged_correct_surviving=sum(sum(r["far_read"]) for r in damaged),
                  damaged_abstentions=sum(r["far_read"].count(False) for r in damaged),
                  main_readouts=[r for r in rows if r["line"]==23 and r["seed"]==11 and r["common"]])
    print(json.dumps(rows if "--all" in sys.argv else result,indent=2))
