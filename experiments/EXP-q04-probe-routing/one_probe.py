"""One A1, a selected material B2 and three separate material crossing witnesses."""
import json
import hashlib
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
EXPERIMENTS = ROOT.parent
for source_dir in ("EXP-r130-crosscheck", "EXP-q04-port-memory/six-cell",
                   "EXP-q04-port-memory/two-cells"):
    sys.path.insert(0, str(EXPERIMENTS / source_dir))
import experiment as donor
from carriers import a_through_I, b_through_I
from contact import collision

R = donor.R
EP = (1, -1)


class Names:
    """Exact DAG representation of the donor's oriented name terms."""
    def __init__(self):
        self.keys = []
        self.ids = {}

    def make(self, term):
        if term not in self.ids:
            self.ids[term] = len(self.keys)
            self.keys.append(term)
        return self.ids[term]

    def left(self, p):
        key = self.keys[p]
        return key[1] if key[0] == 'v' else self.make(('l', p))

    def right(self, p):
        key = self.keys[p]
        return key[2] if key[0] == 'v' else self.make(('r', p))

    def join(self, l, r):
        x, y = self.keys[l], self.keys[r]
        if x[0] == 'l' and y[0] == 'r' and x[1] == y[1]:
            return x[1]
        return self.make(('v', l, r))


def advance(ring, ports, probe):
    mid = R.interact(ring, EP)
    mapped = b_through_I(ring, ports)
    carried = a_through_I(ring, {probe:'probe'}) if probe is not None else {}
    index = {n:i for i,(n,w) in enumerate(mid)}
    after = R.transport(mid, 2)
    ports = {k: after[index[n]][0] for k,n in mapped.items()}
    probe = after[index[next(iter(carried))]-1][0] if carried else None
    return after, ports, probe


def trajectory(center, delayed, *, rotate=0, rename=0, vacant=False, capture=False,
               cut_on=None, literal=False, stop=800):
    case = dict(mask="011111" if delayed else "111111", gap=2, omitted=[1,2,3,4,5])
    ring,station,tags=donor.launch(case, rotation=rotate, rename=rename)
    ports = {str(j):("atom",rename+j) for j in (3,4,5,6)}
    assert station == ports["5"]
    probe = next(iter(tags))
    ring = tuple((n, center if n==("atom",rename) else 0 if vacant and n==probe else word) for n,word in ring)
    if vacant:
        probe = None
    names = Names()
    ring = list(ring)
    receiver = donor.Receiver()
    seen, events, snapshots, hits, captured = [], [], {}, [], []
    first_checks = []
    exact_names = {}
    applied = []
    tagged_state = {}
    with ExitStack() as stack:
        if not literal:
            ring=[(names.make(n),word) for n,word in ring]
            ports={k:names.make(n) for k,n in ports.items()}
            probe=names.make(probe) if probe is not None else None
            for op in ('left','right','join'):
                stack.enter_context(patch.object(R, op, getattr(names,op)))
        for q in range(stop+1):
            where = {n:i for i,(n,w) in enumerate(ring)}
            assert len(where)==len(ring)
            assert [n for n,v in ring if v&1] == ([] if probe is None else [probe])
            station=ports["5"]
            assert dict(ring)[station]&8
            si=where[station]
            aligned=tuple(v for n,v in ring[si:]+ring[:si])
            if q <= 6 or q in (34,37,38,120,stop):
                snapshots[q]=dict(size=len(ring), nonzero=[(j,v) for j,v in enumerate(aligned) if v])
            if q<=9:
                def digest_node(term):
                    if term not in exact_names:
                        x = term if literal else names.keys[term]
                        arg = str(x[1]) if x[0]=='atom' else ','.join(digest_node(c) for c in x[1:])
                        exact_names[term] = hashlib.sha256((x[0]+'('+arg+')').encode()).hexdigest()
                    return exact_names[term]
                named = [[digest_node(n),v] for n,v in ring]
                fingerprint=hashlib.sha256(json.dumps(named,separators=(',', ':')).encode()).hexdigest()
                first_checks.append(dict(named_sha256=fingerprint, words=aligned, b_sites=[(where[n]-si)%len(ring) for n in ports.values()]))
            if center==12 and not capture and not vacant and cut_on is None and q >= (37 if delayed else 5):
                n=q+98
                fixed={0:8,2:2,92:12,99+32*delayed:1,n-3:8,n-1:2}
                assert len(aligned)==n and {j:v for j,v in enumerate(aligned) if v}==fixed
            if probe is not None:
                for port,n in ports.items():
                    if n==probe:
                        seen.append([q,port])
            if probe==station:
                hits.append(q)
                half=6
                window=tuple(aligned[j%len(aligned)] for j in range(-half,half+1))
                key=tuple(ring[si:]+ring[:si])
                same=[k for k,old in tagged_state.items() if old==key]
                tagged_state[q]=key
                offsets={label:(where[n]-si)%len(ring) for label,n in ports.items()}
                events.append(dict(q=q, size=len(ring), port_offsets=offsets, window=window, D_test=collision(aligned)[0],
                                   same_named_ring_as=same,
                                   same_words_as=[r['q'] for r in events if tuple(r['words'])==aligned],
                                   words=aligned))
            if capture:
                new_word, signals, overflow=receiver.step(aligned[0])
                assert not overflow and not signals[0]
                if probe==station:
                    captured.append(q)
                    probe=None
                ring=list(ring)
                ring[si]=(station,new_word)
            if cut_on is not None and q==cut_on:
                matches=[i for i,(_,v) in enumerate(ring) if v==12]
                assert len(matches)==1
                i=matches[0]
                ring=list(ring)
                ring[i]=(ring[i][0],8)
                applied.append(q)
            if q < stop:
                ring,ports,probe=advance(ring,ports,probe)
    # Count crossings on each interval open on the left, closed on the right.
    laps=[dict(first=a, last=b, witnesses=[k for t,k in seen if a<t<=b])
          for a,b in zip(hits,hits[1:])]
    return dict(core=center, delayed=delayed, stop=stop, hits=hits, laps=laps, events=events,
                captured_at=captured, stored=[c.stored for c in receiver.cells],
                impulse_cut=applied, snapshots=snapshots, prefix=first_checks)


def brief(row):
    return {k:v for k,v in row.items() if k not in ("events","prefix")}


def main():
    cases={}
    for pos in (False,True):
        for core in (12,8,4):
            name=f"{core}_{int(pos)}"
            run=trajectory(core,pos)
            short=trajectory(core,pos,literal=True,stop=9)
            assert run['prefix']==short['prefix']
            base=34 if pos else 2
            if core==12:
                assert run['hits']==[base]
                for t,s in run['snapshots'].items():
                    if t<base+3: continue
                    n=t+98; h=99+32*pos
                    assert s==dict(size=n, nonzero=[(0,8),(2,2),(92,12),(h,1),(n-3,8),(n-1,2)])
            else:
                assert len(run['hits'])>=7
                for k,t in enumerate(run['hits']):
                    assert t==base+(96*k if core==4 else 96*k+k*k)
                for lap in run['laps']:
                    assert lap['witnesses']==['4','3','6','5'],lap
            cases[name]=run
    # Same connected source, but with the intended absorbing receiver active.
    captured=trajectory(12,False,capture=True,stop=125)
    assert captured['hits']==captured['captured_at']==[2]
    assert captured['stored']==[0,0,0,0,0,1]
    blank=trajectory(8,False,vacant=True,stop=800)
    assert blank['hits']==[]
    for late in (False,True):
        rows=cases[f"8_{int(late)}"]["events"]
        assert len(rows)>=8 and all(e['D_test']==9 for e in rows)
        def window(e, rad):
            w=e['words']
            return tuple(w[j%len(w)] for j in range(-rad,rad+1))
        assert window(rows[6],6)==window(rows[5],6)==window(rows[7],6)
        assert window(rows[6],7)==window(rows[7],7)
        assert [k for k,e in enumerate(rows) if window(e,8)==window(rows[6],8)]==[6]
        words4=cases[f"4_{int(late)}"]["events"]
        assert all(e['words']==words4[0]['words'] for e in words4)
        for s in (cases[f"8_{int(late)}"],cases[f"4_{int(late)}"]):
            assert all(e['D_test']==9 for e in s['events'])
    relabel=trajectory(8,False,rotate=41,rename=183)
    assert relabel['hits']==cases['8_0']['hits'] and relabel['laps']==cases['8_0']['laps']
    intervention=trajectory(12,False,cut_on=6)
    assert len(intervention['hits'])>=7
    for lap in intervention['laps']:
        assert lap['witnesses']==['4','3','6','5'],lap
    result=dict(runs=cases, capture=brief(captured), empty=brief(blank),
                renamed=brief(relabel), intervention=intervention,
                observation="q is the entry cut before I; no additional D is executed")
    print(json.dumps(result, ensure_ascii=False, separators=(',',':')))


if __name__=='__main__':
    main()
