"""All decisions are made at material ports. Q and lap indices are diagnostic only."""
from collections import deque
from contextlib import ExitStack
from dataclasses import dataclass
import json
from unittest.mock import patch

import one_probe as base

R, EP = base.R, base.EP


class Ring:
    """Named receptor ring with its mounted contacts and passive A2 identities."""
    def __init__(self, words, mounts, origin, names):
        self.nodes = tuple((names.make(("atom", origin+i)), v) for i,v in enumerate(words))
        self.mounts = {k:self.nodes[i][0] for k,i in mounts.items()}
        self.markers = {}

    def exchange(self, port, particle):
        node = self.mounts[port]
        i = next(i for i,(n,_) in enumerate(self.nodes) if n==node)
        old = self.markers.pop(node,None)
        assert bool(self.nodes[i][1]&4) == (old is not None)
        if particle is not None:
            self.markers[node] = particle
        words = list(self.nodes)
        words[i] = (node, (words[i][1]&~4) | (4 if particle is not None else 0))
        self.nodes = tuple(words)
        return old

    def step(self, observe=None):
        before = self.nodes
        mid = R.interact(before, EP)
        if observe is not None:
            observe(before,mid)
        b = base.b_through_I(before, self.mounts)
        a = base.a_through_I(before,self.markers)
        pos = {n:i for i,(n,v) in enumerate(mid)}
        after = R.transport(mid,2)
        self.mounts = {k:after[pos[n]][0] for k,n in b.items()}
        self.markers = {after[pos[n]-1][0]:tag for n,tag in a.items()}
        assert {n for n,w in after if w&4} == set(self.markers)
        self.nodes = after


@dataclass(frozen=True)
class Settings:
    length: int = 7
    broken: bool = False
    source_open: bool = True
    output_open: bool = True
    stock_full: bool = True
    reverse_tags: bool = False


class Apparatus:
    def __init__(self, spec, names):
        self.spec = spec
        # Each independent fixed wire mount is a B1 port; messenger uses the A2 lane.
        end, start, cut = 0, spec.length, spec.length//2
        mounts = dict(tx=start, rx=end, cut=cut)
        assert len(set(mounts.values())) == 3
        wire_words = [0]*23
        for i in mounts.values():
            wire_words[i] = 2
        self.wire = Ring(wire_words,mounts,10000,names)
        self.exec = Ring([0,8,0],{"act":1},20000,names)
        # Prepared uniformly active circular supply. Unused quanta remain on the belt.
        self.stock = deque(range(1,1602) if spec.stock_full else [None]*1601)
        if spec.reverse_tags:
            self.stock.reverse()
        self.total = sum(x is not None for x in self.stock)
        self.in_stock = self.total
        self.drains = {"break":[],"bypass":[],"output_open_circuit":[],"returned":[]}
        self.roots = names
        self.spent = set()

    def collect(self, label, tag):
        if tag is not None:
            assert tag not in self.spent
            self.drains[label].append(tag)
            self.spent.add(tag)

    def step(self, tx_word, rx_word, *, interrupt_middle=False):
        local_send = tx_word==3 and self.spec.source_open
        local_receive = rx_word==9
        inlet = self.stock.popleft()
        launch = None
        if local_send:
            launch = inlet
            inlet = self.wire.exchange("tx",inlet)
            self.in_stock += int(inlet is not None)-int(launch is not None)
        self.stock.append(inlet)
        lost = self.wire.exchange("cut",None) if self.spec.broken or interrupt_middle else None
        self.collect("break",lost)
        raw = self.wire.exchange("rx",None)
        routed = raw if local_receive else None
        self.collect("bypass",None if local_receive else raw)
        if not self.spec.output_open:
            self.collect("output_open_circuit",routed)
            routed=None
        returned = self.exec.exchange("act",routed)
        self.collect("returned",returned)
        port = self.exec.mounts["act"]
        frame = {}
        def observe(before,mid):
            x,y = dict(before),dict(mid)
            if x[port] == 12:
                assert y[R.left(port)]==8 and y[R.right(port)]==4 and port not in y
                def read(n):
                    term=self.roots.keys[n]
                    return term if term[0]=='atom' else (term[0],*(read(i) for i in term[1:]))
                frame.update(parent=read(port), word=x[port], after_I=[
                    [read(R.left(port)),8],[read(R.right(port)),4]], nodes_before=len(x), nodes_after_I=len(y))
            else:
                assert x[port]==8 and y[port]==8
        self.exec.step(observe)
        self.wire.step()
        assert len(self.wire.nodes)==23
        assert bool(frame)==(routed is not None)
        assert self.total==self.in_stock+len(self.wire.markers)+len(self.exec.markers)+len(self.spent)
        return dict(launch=launch,raw=raw,cut=lost,routed=routed,returned=returned,split=frame or None)

    def account(self):
        all_tags=[t for t in self.stock if t is not None]+list(self.wire.markers.values())+list(self.exec.markers.values())
        all_tags += [t for batch in self.drains.values() for t in batch]
        assert len(all_tags)==len(set(all_tags))==self.total
        assert set(all_tags)==set(range(1,self.total+1))
        return dict(initial=self.total,left_on_source=self.in_stock,in_wire=len(self.wire.markers),
                    in_exec=len(self.exec.markers),drain_counts={k:len(v) for k,v in self.drains.items()})


def prepare(names, launch, core, rename, shift, blank):
    values = [0]*96
    for i,v in ((0,core),(3,8),(4,2),(5,8),(6,2)):
        values[i] = v
    assert values[launch]==0
    values[launch]=0 if blank else 1
    ring = tuple((names.make(("atom",i+rename)),v) for i,v in enumerate(values))
    ports = {str(i):ring[i][0] for i in (3,4,5,6)}
    return ring[shift:]+ring[:shift],ports,None if blank else ring[launch][0]


def run(launch=7, core=8, settings=Settings(), rename=0, shift=0, blank=False, stop=1100, single_cut=None):
    names=base.Names()
    ring,ports,probe=prepare(names, launch, core, rename, shift, blank)
    rawring, rawports, rawprobe = ring, ports.copy(), probe
    device=Apparatus(settings,names)
    hist=dict(tx=[],rx=[],splits=[],crossings=[],visits=[],wire_events=[],wire_paths={})
    most_recent=None
    with ExitStack() as stack:
        for op in ("left","right","join"):
            stack.enter_context(patch.object(R,op,getattr(names,op)))
        for q in range(stop+1):
            assert (ring,ports,probe)==(rawring,rawports,rawprobe)
            assert [(n) for n,w in ring if w&1]==([] if probe is None else [probe])
            words=dict(ring)
            if core==8:
                assert not any(word&4 for word in words.values())
            tx,rx=words[ports["6"]],words[ports["5"]]
            assert tx&2 and rx&8
            if probe is not None:
                for k,node in ports.items():
                    if probe==node:hist["crossings"].append([q,k])
            if tx==3:
                hist["tx"].append(q)
                most_recent=q
                local = dict(R.interact(ring,EP))
                assert ports["6"] not in local and local[R.left(ports["6"])]==1 and local[R.right(ports["6"])]==2
            if rx==9:
                hist["rx"].append(q)
                assert dict(R.interact(ring,EP))[ports["5"]]==9
                hist["visits"].append(dict(q=q,lap=len(hist["rx"])-1,tx=most_recent,
                                          elapsed=q-most_recent if most_recent is not None else None))
            inbox=word_path(device.wire)
            evt=device.step(tx,rx,interrupt_middle=(single_cut is not None and q==single_cut))
            for it in inbox:
                hist["wire_paths"].setdefault(it[0],[]).append([q,it[1]])
            if evt["launch"] is not None:
                hist["wire_paths"].setdefault(evt["launch"],[]).append([q,settings.length])
            if any(v is not None for v in evt.values()):
                hist["wire_events"].append(dict(q=q,tx_word=tx,rx_word=rx,**evt))
            if evt["split"]:hist["splits"].append(q)
            if q<stop:
                ring,ports,probe=base.advance(ring,ports,probe)
                rawring,rawports,rawprobe=base.advance(rawring,rawports,rawprobe)
    for a,b in zip(hist["rx"],hist["rx"][1:]):
        assert [k for t,k in hist["crossings"] if a<t<=b]==["4","3","6","5"]
    # Independent verification of arrival / cut using witness identities and raw cut stamps.
    paths=hist['wire_paths']
    for e in hist['wire_events']:
        if e['raw'] is not None:
            p=paths[e['raw']]
            assert p==[[e['q']-settings.length+j,settings.length-j] for j in range(settings.length+1)]
        if e['cut'] is not None:
            p=paths[e['cut']]
            assert p[-1]==[e['q'],settings.length//2] and not any(x[1]==0 for x in p)
    return dict(launch_position=launch,core=core,settings=vars(settings),stop=stop,
                rename=rename,shift=shift,blank=blank,single_cut=single_cut,**hist,account=device.account())


def word_path(wire):
    where={n:i for i,(n,v) in enumerate(wire.nodes)}
    return [(tag,(where[n]-where[wire.mounts["rx"]])%len(wire.nodes)) for n,tag in wire.markers.items()]


def main():
    all_runs={}
    for s in (7,39):
        for label,setting in [("standard",Settings()),("short",Settings(length=6)),("long",Settings(length=8)),
                              ("broken",Settings(broken=True)),("no_source",Settings(source_open=False)),
                              ("no_output",Settings(output_open=False)),("vacuum_stock",Settings(stock_full=False))]:
            row=run(s,settings=setting)
            all_runs[f"{s}-{label}"]=row
            baseline=all_runs[f"{s}-standard"]
            assert row['rx']==baseline['rx'] and row['tx']==baseline['tx']
            expected={'standard':614,'short':507,'long':723}.get(label)
            assert row['splits']==([] if expected is None else [expected+s-7]),(s,label,row['splits'])
            assert row['rx'][5:8]==[507+s-7,614+s-7,723+s-7]
            if label=='broken':
                assert row['account']['drain_counts']['break']>0 and not any(e['raw'] for e in row['wire_events'])
    for s in (7,39):
        ref=all_runs[f"{s}-standard"]
        target=ref['splits'][0]
        clipped_time=target-3
        for delta in (-1,0,1):
            clipped=run(s,single_cut=clipped_time+delta)
            all_runs[f"{s}-snapshot-{delta}"]=clipped
            assert clipped['rx']==ref['rx'] and clipped['tx']==ref['tx']
            assert clipped['crossings']==ref['crossings']
            assert clipped['splits']==([] if delta==0 else [target])
            if delta==0:
                primary=next(e for e in ref['wire_events'] if e['q']==target)['routed']
                assert [(e['q'],e['cut']) for e in clipped['wire_events'] if e['cut'] is not None]==[(clipped_time,primary)]
                received=lambda row:{e['raw'] for e in row['wire_events'] if e['raw'] is not None}
                assert received(ref)-received(clipped)=={primary} and received(clipped)<=received(ref)
                assert clipped['account']['drain_counts']['returned']==0
        reversed_tags=run(s,settings=Settings(reverse_tags=True))
        assert reversed_tags['splits']==ref['splits'] and reversed_tags['rx']==ref['rx']
        hit_tag=lambda row:next(e['routed'] for e in row['wire_events'] if e['routed'] is not None)
        assert hit_tag(reversed_tags)!=hit_tag(ref)
        all_runs[f"{s}-reversed-tags"]=reversed_tags
    for s in (13,24,52):
        row=run(s)
        assert row['splits']==[614+s-7]
        all_runs[f"{s}-heldout"]=row
    for label,kwargs in [('relabelled',dict(shift=41,rename=183)),('other_core',dict(core=4)),
                         ('original_core',dict(core=12)),('no_probe',dict(blank=True))]:
        row=run(**kwargs)
        assert row['splits']==([614] if label=='relabelled' else []),(label,row['splits'])
        all_runs[label]=row
    return all_runs


if __name__=="__main__":
    print(json.dumps(main(), indent=2, ensure_ascii=False))
