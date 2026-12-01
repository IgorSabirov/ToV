"""Two existing B1 ports share a D contact; both A2 channels initially empty."""
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch
import json
import sys

from actuator import Ring, prepare, word_path
import one_probe as base
from contact import collision
R, EP = base.R, base.EP


def replace_words(nodes, words):
    return tuple((n,v) for (n,_),v in zip(nodes,words,strict=True))


def apply_D(main, source, wire, emitter, joined):
    # Each ordinary ring has edges U->T and E->V. During D use E->T and U->V.
    if not joined:
        return tuple(replace_words(r,collision(tuple(v for _,v in r))) for r in (main,wire))
    t = next(i for i,(n,_) in enumerate(main) if n==source)
    e = next(i for i,(n,_) in enumerate(wire) if n==emitter)
    edge_order = main[t:]+main[:t]+wire[e+1:]+wire[:e+1]
    before = tuple(v for _,v in edge_order)
    after = collision(before)
    assert collision(after,inverse=True)==before
    by_name = dict(replace_words(edge_order,after))
    return tuple(tuple((n,by_name[n]) for n,_ in r) for r in (main,wire))


def one_bit(nodes,site,bit):
    return tuple((n,v & ~bit if n==site else v) for n,v in nodes)


def truth_on_snapshot(main,t,wire,e):
    out=[]
    for matter, leg in ((True,True),(False,True),(True,False),(False,False)):
        m=main if matter else one_bit(main,t,1)
        l=wire if leg else one_bit(wire,e,2)
        x,y=apply_D(m,t,l,e,True)
        out.append([dict(m)[t],dict(l)[e],dict(x)[t],dict(y)[e]])
    assert out==[[3,2,3,6],[2,2,2,2],[3,0,3,0],[2,0,2,0]]
    return out


def run(launch=7,length=7,joined=True,b_leg=True,cut=False,blank=False,
        output=True,rename=0,shift=0,stop=1100,snapshot_cut=None):
    names=base.Names()
    main,ports,probe=prepare(names,launch,8,rename,shift,blank)
    reference,ref_ports,ref_probe=main,ports.copy(),probe
    emitter=length
    taps=dict(tx=emitter,rx=0,cut=length//2)
    wire_words=[0]*23
    for i in taps.values(): wire_words[i]=2
    if not b_leg: wire_words[emitter]=0
    wire=Ring(wire_words,taps,10000,names)
    actuator=Ring([0,8,0],{"act":1},20000,names)
    paths={}
    drains={k:[] for k in ("bypass","cut","output","returned")}
    log=[]; visits=[]; crossings=[]; split_at=[]; sx=[]
    native_changes=[0,0]
    born=0
    for r in (main,wire.nodes,actuator.nodes): assert not any(w&4 for _,w in r)
    with ExitStack() as stack:
        for op in ("left","right","join"):
            stack.enter_context(patch.object(R,op,getattr(names,op)))
        for q in range(stop+1):
            assert (main,ports,probe)==(reference,ref_ports,ref_probe)
            original=main
            assert [n for n,v in main if v&1]==([] if probe is None else [probe])
            assert not any(v&4 for _,v in main)
            for k,p in ports.items():
                if p==probe:crossings.append([q,k])
            t=ports['6']; b=ports['5']; e=wire.mounts['tx']
            txw,rxw=dict(main)[t],dict(main)[b]
            if rxw==9: visits.append(q)
            mid = R.interact(main,EP)
            for k,nodes in enumerate((main,mid)):
                word=tuple(v for _,v in nodes)
                native_changes[k]+=int(collision(word)!=word)
            for tag,where in word_path(wire):
                paths[tag].append([q,where])
            pre=wire.nodes
            main,wnew=apply_D(main,t,pre,e,joined)
            assert main==original
            changes=[(n,u,v) for (n,u),(_,v) in zip(pre,wnew) if u!=v]
            launched=None
            if changes:
                assert changes==[(e,2,6)] and txw==3
                born+=1
                launched=born
                assert e not in wire.markers
                wire.markers[e]=born
                paths[born]=[[q,length]]
            wire.nodes=wnew
            if txw==3 and b_leg and joined:
                assert changes
                if q in (607,639) and length==7:
                    truth=truth_on_snapshot(original,t,pre,e)
                    tmid=base.b_through_I(original,{'tx':t})['tx']
                    x,y=apply_D(mid,tmid,pre,e,True)
                    sx.append(dict(q=q,before_I=truth, after_I_source=dict(mid)[tmid],
                                   post_I_emitter=[dict(pre)[e],dict(y)[e]]))
            removed=wire.exchange("cut",None) if cut or q==snapshot_cut else None
            if removed is not None:drains['cut'].append(removed)
            received=wire.exchange("rx",None)
            selected=received if rxw==9 else None
            if received is not None and selected is None:drains['bypass'].append(received)
            if not output and selected is not None:
                drains['output'].append(selected); selected=None
            returned=actuator.exchange("act",selected)
            if returned is not None:drains['returned'].append(returned)
            target=actuator.mounts['act']
            frames=[]
            def inspect(before,middle):
                old=dict(before); now=dict(middle)
                if old[target]==12:
                    assert target not in now and now[R.left(target)]==8 and now[R.right(target)]==4
                    assert len(middle)==len(before)+1
                    frames.append(dict(parent=names.keys[target],word=old[target],children=[8,4]))
                else: assert old[target]==now[target]==8
            actuator.step(inspect)
            assert bool(frames)==(selected is not None)
            if frames:split_at.append(q)
            wire.step()
            assert len(wire.nodes)==23 and not any(v&1 for _,v in wire.nodes)
            assert (dict(wire.nodes)[wire.mounts['tx']]&2)==(2 if b_leg else 0)
            if any(v is not None for v in (launched,received,removed,selected,returned)):
                log.append(dict(q=q,source=txw,station=rxw,launched=launched,
                                arrived=received,at_cut=removed,to_executor=selected,
                                left_executor=returned,split=frames))
            ids=[t for d in drains.values() for t in d]+list(wire.markers.values())+list(actuator.markers.values())
            assert sorted(ids)==list(range(1,born+1))
            if q<stop:
                main,ports,probe=base.advance(main,ports,probe)
                reference,ref_ports,ref_probe=base.advance(reference,ref_ports,ref_probe)
    for a,b in zip(visits,visits[1:]):
        assert [k for q,k in crossings if a<q<=b]==['4','3','6','5']
    for event in log:
        tag=event['arrived']
        if tag is not None:
            assert paths[tag]==[[event['q']-length+i,length-i] for i in range(length+1)]
    return dict(launch=launch,length=length,joined=joined,b_leg=b_leg,cut=cut,blank=blank,
                output=output,shift=shift,rename=rename,snapshot_cut=snapshot_cut,stop=stop,
                visits=visits,crossings=crossings,splits=split_at,emitted=born,
                native_D_changes=native_changes,drains=drains,paths=paths,events=log,snapshots=sx)


def main():
    all_runs={}
    for pos in (7,39):
        for title,params in [('shared',{}),('separate',dict(joined=False)),
                      ('empty_emitter',dict(b_leg=False)),('broken',dict(cut=True)),
                      ('short',dict(length=6)),('long',dict(length=8)),
                      ('unplugged',dict(output=False)),('blank',dict(blank=True)),
                      ('one_cut',dict(snapshot_cut=611+pos-7))]:
            row=run(pos,**params)
            all_runs[f'{pos}-{title}']=row
            target={'shared':614,'short':507,'long':723}.get(title)
            assert row['splits']==([] if target is None else [target+pos-7]),(pos,title,row['splits'])
            if title!='blank':
                expected=all_runs[f'{pos}-shared']['visits']
                assert row['visits']==expected and row['native_D_changes']==[0,0]
            if title in ('separate','empty_emitter','blank'):assert row['emitted']==0
            if title=='one_cut':assert len(row['drains']['cut'])==1
        for frame in all_runs[f'{pos}-shared']['snapshots']:
            assert frame['post_I_emitter']==[2,2]
    for pos in (13,24,52):
        x=run(pos);assert x['splits']==[614+pos-7];all_runs[f'{pos}-heldout']=x
    x=run(7,rename=207,shift=36);assert x['splits']==[614]
    all_runs['renamed']=x
    print(json.dumps(all_runs,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
