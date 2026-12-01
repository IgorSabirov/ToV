"""Material readout of the sixth QD memory port. Python 3.10+."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
from model import local_step
from replay import Dense, check_local_law

SOURCES = (39, 43, 47, 51, 55, 59)
LATE = (143, 43, 47, 51, 55, 59)
CELLS = (32, 29, 26, 23, 20, 17)
RECEIVER = {13: 2, 14: 8, 15: 2}
PROBE = 7
CARGO = 9
OUT = 14


def masks():
    return (''.join(bits) for bits in itertools.product('01', repeat=6))


def bank(mask, sources=SOURCES):
    w = {16+i:int(v) for i,v in enumerate('288'*6+'2222')}
    tags = {}
    for j,(on,x) in enumerate(zip(mask,sources),1):
        if on == '1':
            w[x] = 1
            tags[j] = (x,1)
    return w,tags


def expect(mask, sources, t):
    active = sorted((x,j) for j,(on,x) in enumerate(zip(mask,sources),1) if on=='1')
    return {j: ((x-t,1) if t<=x-p else (p,2)) for (x,j),p in zip(active,CELLS)}


def freeze(w, s):
    return not w.get(s,0) and all(not v&5 for x,v in w.items() if x>s)


def register(w,tags,mask,sources,t):
    wanted = expect(mask,sources,t)
    assert {j:tags[j] for j in wanted} == wanted
    filled = {p for p,leg in wanted.values() if leg==2}
    for p in CELLS:
        v = w.get(p,0)
        assert bool(v&2) == (p in filled)
        assert p not in filled or not v&8


def install(w,tags,mode):
    for x,v in RECEIVER.items():
        assert w.get(x,0)==0
        w[x] = v
    tags[CARGO]=(15,2)
    if mode != 'no_probe':
        assert not w.get(18,0)&1
        w[18] = w.get(18,0)|1
        tags[PROBE] = (18,1)
    if mode != 'no_guard':
        assert not w.get(19,0)&4
        w[19] = w.get(19,0)|4
    if mode == 'toggle_b1':
        w[17] ^= 2
        for j,v in list(tags.items()):
            if v == (17,2):
                del tags[j]
                break
        else:
            tags[8] = (17,2)
        if not w[17]:
            del w[17]


def run(mask, sources=SOURCES, start=80, mode='ordinary', journal=False, dense=False):
    w,tags = bank(mask,sources)
    ref = Dense(w,tags,608,248) if dense else None
    rows,output = [],[]
    first_mem = None
    captures = []
    releases = []
    state_at_launch = None
    retained = True
    guard_loss = None
    before_fault = None
    for t in range(max(sources)+start+55):
        if t==start:
            state_at_launch = [(x,w.get(x,0)) for x in range(13,21)]
            install(w,tags,mode)
            if dense:
                ref = Dense(w,tags,608,248)
        if ref:
            ref.check(w,tags)
        if t<start or mode=='ordinary':
            register(w,tags,mask,sources,t)
        if any(p==(17,2) for j,p in tags.items() if j<=6) and first_mem is None:
            first_mem = t
        if t>start:
            for j,pos in expect(mask,sources,t).items():
                if tags.get(j)!=pos:
                    retained=False
                    if guard_loss is None:guard_loss=t-start
        z,nt,d=local_step(w,tags)
        if ref:ref.advance(d)
        if t>=start:
            r=t-start
            if tags[CARGO]==(15,2) and nt[CARGO]==(14,1):
                releases.append(r)
            if w.get(OUT,0)&2:
                output.append(r)
            if (w.get(OUT,0),d.get(OUT,0))==(9,6):
                captures.append((r,[j for j,pos in tags.items() if pos==(OUT,1)]))
            if journal and (r<=9 or abs(t-(max(sources)-17))<=4):
                rows.append(dict(t=t,r=r,pre=[w.get(x,0) for x in range(12,21)],
                                 post_D=[d.get(x,0) for x in range(12,21)],tags=dict(tags)))
            if r==1 and mode=='cut_wire' and d.get(16,0)&4:
                assert z[15]&4
                z[15]&=~4
                if not z[15]:del z[15]
                before_fault=dict(source=16,destination=15,lane='a2',r=r)
                if dense:ref = Dense(z,nt,608,248)
            if r>1 and freeze(w,12):
                return dict(first_read_F=first_mem,launch=state_at_launch,first_out=output[:1],
                            continuous=not output or len(output)==r-output[0]+1,
                            captures=captures,cargo_releases_on_D=releases,retained=retained,first_changed_tag=guard_loss,
                            frozen_at=r,final_words=sorted((x,v) for x,v in w.items() if x>12),
                            last_tags=tags,cut=before_fault,frames=rows)
        w,tags=z,nt
    raise AssertionError(('no static boundary',mask,mode))


def baseline(mask,ring=False):
    w,tags=bank(mask)
    first_birth=None
    postwrite=[]
    first_error=None
    frame=None
    for t in range(356 if ring else 85):
        z,nt,d=local_step(w,tags,96 if ring else None)
        if first_error is None and any(tags[j]!=pos for j,pos in expect(mask,SOURCES,t).items()):
            first_error=t
        if (w.get(16,0),d.get(16,0))==(2,6) and first_birth is None:
            first_birth=t
            frame=[w.get(x,0) for x in range(15,20)]
        if mask=='111111' and t>=43 and t<=45:
            postwrite.append([t,[w.get(x,0) for x in range(15,20)]])
        if not ring and freeze(w,15):
            return dict(first_birth=first_birth,cut=t,postwrite=postwrite)
        w,tags=z,nt
    return dict(first_birth=first_birth,frame=frame,first_wrong_tag=first_error,end=355)


def early_hardware(mask):
    w,tags=bank(mask)
    w.update(RECEIVER)
    tags[CARGO]=(15,2)
    cargo=None
    first=None
    for t in range(90):
        register(w,tags,mask,SOURCES,t)
        if tags[CARGO]!=(15,2) and cargo is None:cargo=t
        if w.get(OUT,0)&2 and first is None:first=t
        if freeze(w,12):
            return dict(first=first,cargo_first_off=cargo,frozen=t,final=w.get(OUT,0))
        w,tags,_=local_step(w,tags)
    raise AssertionError(mask)


def save(path, obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('data'))
    out=parser.parse_args().out
    out.mkdir(parents=True,exist_ok=True)
    check_local_law()
    blind, prewired, open_bank, ring_bank={},{},{},{}
    for m in masks():
        row=run(m,journal=m in ('011111','111111'),dense=True)
        assert row['first_out']==([5] if m=='111111' else [])
        assert row['captures']==([(4,[PROBE])] if m=='111111' else [])
        assert row['cargo_releases_on_D']==([2] if m=='111111' else [])
        if m!='111111':assert row['last_tags'][CARGO]==(15,2)
        assert row['retained'] and row['continuous']
        if m=='111111':
            assert row['last_tags'][6]==(17,2) and row['last_tags'][PROBE]==(14,2)
        blind[m]=row
        prewired[m]=early_hardware(m)
        assert (prewired[m]['first'] is not None)==(m.count('1')>=2)
        open_bank[m]=baseline(m)
        assert open_bank[m]['first_birth'] is None
        ring_bank[m]=baseline(m,True)
    assert prewired['011111']['first']==33 and prewired['111111']['first']==29
    assert open_bank['111111']['cut']==45 and ring_bank['111111']['first_birth']==116
    assert min(v['first_birth'] for m,v in ring_bank.items()
               if m!='111111' and v['first_birth'] is not None)==124
    assert ring_bank['111001']['first_birth']==124

    controls={}
    for m in ('111111','011111'):
        controls[m]={method:run(m,mode=method,journal=True,dense=True)
                     for method in ('no_probe','no_guard','toggle_b1','cut_wire')}
        assert controls[m]['no_probe']['first_out']==[]
        assert controls[m]['cut_wire']['first_out']==[]
        assert controls[m]['toggle_b1']['first_out']==([] if m=='111111' else [5])
    assert controls['111111']['cut_wire']['retained']
    assert controls['111111']['no_guard']['first_changed_tag']==3
    assert controls['111111']['no_guard']['first_out']==[5]

    delayed={}
    for m in masks():
        early=run(m,LATE,80,journal=m in ('111111','101111'))
        late=run(m,LATE,160)
        assert late['cargo_releases_on_D']==([2] if m=='111111' else [])
        assert late['first_out']==([5] if m=='111111' else []) and late['retained']
        delayed[m]={'early':early,'late':late}
    for m in ('111111','101111'):
        assert delayed[m]['early']['first_out']==[49] and delayed[m]['early']['cargo_releases_on_D']==[46]
    assert delayed['111111']['early']['first_read_F']==127
    assert delayed['101111']['early']['first_read_F'] is None
    # Surgery immediately after the sixth write on the unprobed open line.
    w,tags=bank('111111')
    for _ in range(43): w,tags,_=local_step(w,tags)
    assert w[17]==2 and tags[6]==(17,2)
    without=w.copy()
    del without[17]
    untagged={j:p for j,p in tags.items() if j!=6}
    exterior=[]
    for t in range(43,46):
        assert {x:v for x,v in w.items() if x!=17}==without
        exterior.append(dict(t=t,F=w[17],F_removed=without.get(17,0),cut=freeze(w,15)))
        if t==45: assert freeze(w,15) and freeze(without,15)
        w,tags,d=local_step(w,tags)
        without,untagged,cut_d=local_step(without,untagged)
        assert {x:v for x,v in d.items() if x!=17}==cut_d
    save(out/'stored_bit_without_probe.json',exterior)
    for name,data in [('blind',blind),('controls',controls),('early_hardware',prewired),
                      ('delayed',delayed),('unprobed_line',open_bank),('unprobed_ring96',ring_bank)]:
        save(out/(name+'.json'),data)
    names=['stored_bit_without_probe','blind','controls','early_hardware','delayed','unprobed_line','unprobed_ring96']
    sums=[f"{hashlib.sha256((out/(n+'.json')).read_bytes()).hexdigest()}  {n}.json" for n in names]
    (out/'SHA256SUMS').write_text('\n'.join(sums)+'\n')
    print('PASS: 64 protected reads, 8 interventions, 128 delayed reads, fixed receiver and boundary controls.')


if __name__=='__main__':
    main()
