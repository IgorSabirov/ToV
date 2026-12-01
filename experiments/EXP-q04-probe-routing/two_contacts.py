"""Run the two contacts together through the actual donor D, I and first Q."""
import argparse
from contextlib import ExitStack
import json
import random
from unittest.mock import patch

from emitter import EP, R, Ring, base, collision, replace_words
from fork import neighbours, splice
from judge import read_contact
from live import capture
from routing import return_routes


def edges_of(rings):
    return {n: ring[(i+1) % len(ring)][0]
            for ring in rings for i,(n,_) in enumerate(ring)}


def components(words, edges):
    waiting = set(words)
    out = []
    while waiting:
        start = next(iter(waiting))
        ring = []
        node = start
        while node in waiting:
            waiting.remove(node)
            ring.append((node, words[node]))
            node = edges[node]
        assert node == start
        out.append(tuple(ring))
    return out


def clone_fixture(sample, size, seed, *, mark_new_line=False):
    rng = random.Random(seed)
    names = base.Names()
    old = sample["names"]
    if size == 23:
        wire = sample["wire"]
    else:
        words = [2 if i in (0,3,7) else 0 for i in range(size)]
        if mark_new_line:
            for offset in (1,2):
                words[(7+offset)%size] |= 8
        wire = Ring(words, {"tx":7}, 10000, old)
    main = sample["main"]
    t, e = sample["source"], wire.mounts["tx"]
    count = sum(k[0] == "atom" for k in old.keys)
    atom_ids = iter(rng.sample(range(100000,10000000), count*2))
    copies = []
    for _ in range(2):
        trans = {}
        for i,(typ,*args) in enumerate(old.keys):
            if typ == "atom":
                trans[i] = names.make(("atom",next(atom_ids)))
            elif typ == "v":
                trans[i] = names.join(trans[args[0]],trans[args[1]])
            else:
                trans[i] = (names.left if typ=="l" else names.right)(trans[args[0]])
        def copy_ring(ring):
            vals = tuple((trans[n],w) for n,w in ring)
            offset = rng.randrange(len(vals))
            return vals[offset:] + vals[:offset]
        m, w = copy_ring(main), copy_ring(wire.nodes)
        target, inlet = trans[t],trans[e]
        u = neighbours(m,target)[0]
        prev, v = neighbours(w,inlet)
        i = next(i for i,(n,_) in enumerate(m) if n == target)
        bridge = m[(i+40)%len(m)][0]
        assert dict(m)[bridge] == dict(m)[neighbours(m,bridge)[1]] == 0
        joint = splice(m,target,w,inlet)
        goals = dict(T=target,E=inlet,U=u,V=v,P=prev,L=names.left(target),R=names.right(target))
        copies.append((joint,goals,bridge))
    return names, copies


def native_frames(copies, treatment, common):
    rings = [r for r,_,_ in copies]
    goals = [g for _,g,_ in copies]
    words = dict(node for ring in rings for node in ring)
    initial_edges = edges_of(rings)
    if common:
        a,b = (bridge for _,_,bridge in copies)
        initial_edges[a],initial_edges[b] = initial_edges[b],initial_edges[a]
    for g,mode in zip(goals,treatment,strict=True):
        if mode == "vacant":
            words[g["E"]] &= ~2
    initial = components(words,initial_edges)
    assert len(initial) == (1 if common else 2)
    collided = [replace_words(ring,collision(R.word(ring))) for ring in initial]
    after_D = dict(row for ring in collided for row in ring)
    born = [bool(after_D[g["E"]] & 4) for g in goals]
    assert born == [mode != "vacant" for mode in treatment]
    assert {n for n in words if words[n] != after_D[n]} == {g["E"] for g,b in zip(goals,born) if b}
    for g, mode in zip(goals,treatment,strict=True):
        if mode == "drain":
            after_D[g["E"]] &= ~4
    after_I = [R.interact(ring,EP) for ring in components(after_D,initial_edges)]
    middle = dict(row for ring in after_I for row in ring)
    for g in goals:
        assert after_D[g["T"]] == 3 and g["T"] not in middle
        assert (middle[g["L"]],middle[g["R"]]) == (1,2)
    present = [bool(middle[g["E"]] & 4) for g in goals]
    assert {n for n,w in middle.items() if w&1} == {g["L"] for g in goals}
    assert {n for n,w in middle.items() if w&4} == {g["E"] for g,b in zip(goals,present) if b}
    return goals,middle,edges_of(after_I),born,present


def trials(start, size, seed, common, treatment, names, copies):
    with ExitStack() as stack:
        for attr in ("join","left","right"):
            stack.enter_context(patch.object(R,attr,getattr(names,attr)))
        goals,words,edges,born,present = native_frames(copies,treatment,common)
        private = list(words)
        random.Random(seed+58013).shuffle(private)
        opaque = {n:i for i,n in enumerate(private)}
        word_input = tuple(words[n] for n in private)
        graph_input = tuple(opaque[edges[n]] for n in private)
        for model in ("native","split","signal","wrong_partner"):
            decoded = return_routes(word_input,graph_input,size,model)
            actual = {n:private[decoded[i]] for i,n in enumerate(private)}
            if model == "native":
                assert actual == edges
            rings = components(words,actual)
            after = dict(row for ring in rings for row in R.transport(ring,2))
            obs = [read_contact(i,goals,actual,after,born[i],present[i]) for i in (0,1)]
            predicted = dict(native=[False]*2,split=[True]*2,
                             signal=present,wrong_partner=[False]*2)[model]
            assert [r["own_pair"] for r in obs] == predicted
            assert [r["own_probe"] for r in obs] == predicted
            assert [r["mixed"] for r in obs] == [model=="wrong_partner"]*2
            expected_count = dict(native=0,split=4,signal=2*sum(present),wrong_partner=4)[model]
            assert sum(actual[n]!=v for n,v in edges.items()) == expected_count
            yield dict(start=start,line=size,seed=seed,common=common,treatment=treatment,model=model,
                       changed_edges=expected_count, components_before_Q=len(rings), observations=obs)


def simulate():
    rows = []
    treatments = [("active","vacant"),("vacant","active"),("active","drain"),("drain","active"),
                  ("active","active"),("vacant","vacant")]
    for start in (7,39):
        sample = capture(start)
        for size in (23,9,11,47):
            for seed in (11,43,97):
                names,copies = clone_fixture(sample,size,seed)
                for common in (False,True):
                    for treatment in treatments:
                        rows.extend(trials(start,size,seed,common,treatment,names,copies))
    return rows


def summarize(rows):
    by_model = {}
    for key in ("native","split","signal","wrong_partner"):
        group = [r for r in rows if r["model"] == key]
        by_model[key] = dict(runs=len(group),both_own=sum(all(o["own_pair"] for o in r["observations"]) for r in group),
                             mixed_runs=sum(any(o["mixed"] for o in r["observations"]) for r in group),
                             live_signals_on_own_wire=sum(o["own_wire"] is True for r in group for o in r["observations"]),
                             own_probes=sum(o["own_probe"] for r in group for o in r["observations"]))
    return dict(preparations=len(rows)//4,model_runs=len(rows),by_model=by_model,
                main_readouts=[r for r in rows if r["line"]==23 and r["seed"]==11 and not r["common"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--all",action="store_true")
    args = parser.parse_args()
    rows = simulate()
    print(json.dumps(rows if args.all else summarize(rows),indent=2))
