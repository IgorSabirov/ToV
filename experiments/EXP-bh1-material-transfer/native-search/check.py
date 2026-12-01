"""Find the material address of a tagged a2 under the archived R130 and R150 rules."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

TOV = '7087b870108b355a5458b0b61af27d4e1ddafb29'
VM = '48c9fddb6f3acad5b238e68c8e17ba8be0bc4922'
Q03 = '307cd9a12f1ec175b15f4bba1fb1fb71fa494b54'
FLOQUET = 'analysis/R150_THREE_GENERATIONS/floquet'


def git_file(repo, rev, name):
    return subprocess.check_output(['git','-C',str(repo),'show',rev+':'+name])


def transfer(r, site):
    left, right = r['left'], r['right']
    return r['join'](right(left(site)),left(right(site)))


def owner(ring, bit):
    name, = (n for n,w in ring if w & bit)
    return name


def native_scan(r):
    total = launched = 0
    by_size = {}
    for size in range(1,9):
        hits = 0
        for slots in product(range(size),repeat=4):
            total += 1
            words = [0]*size
            for k,i in enumerate(slots):
                words[i] |= 1<<k
            if slots[2] != slots[3] or words[slots[2]]!=12:
                continue
            ring = r['named'](words)
            c = owner(ring,4)
            src = r['right'](c)
            dst = transfer(r,c)
            mid = r['interact'](ring,(1,-1))
            out = r['transport'](mid,2)
            assert owner(mid,4)==src and owner(mid,8)==r['left'](c)
            assert owner(out,4)==owner(out,8)==dst
            hits += 1
        launched += hits
        by_size[size] = hits
    return dict(marked_placements=total, eligible=launched, predicted_and_met=launched,
                eligible_by_size=by_size)


def swap_channels(ring):
    return tuple((n,((w&3)<<2)|(w>>2)) for n,w in ring)


def local_branches(r, ref, ring):
    i1 = lambda s:r['interact'](s,(1,))
    i2 = lambda s:swap_channels(r['interact'](swap_channels(s),(-1,)))
    both = i2(i1(ring))
    assert r['equal'](both,i1(i2(ring))) and r['equal'](both,r['interact'](ring,(1,-1)))
    out = {}
    for key,mid in [(0,ring),(1,i1(ring)),(2,i2(ring)),(3,both)]:
        nxt = r['transport'](mid,2)
        k = [n for n,_ in mid].index(owner(mid,4))
        expected_seam = r['join'](r['right'](mid[k-1][0]),r['left'](mid[k][0]))
        assert owner(nxt,4)==expected_seam
        word = ref['canonical'](r['word'](nxt))
        out[key] = (mid,nxt,word)
    return out


def alternatives(r, ref, ring):
    out = local_branches(r,ref,ring)
    w0 = ref['canonical'](r['word'](ring))
    for model, expected in [('shared',{0:1-1j,3:1+1j}),('separate',{0:-1j,1:1,2:1,3:1j})]:
        merged = defaultdict(complex)
        for key,numerator in expected.items():
            merged[out[key][2]]+=numerator
        assert dict(merged)==dict(ref['branches'](w0,model))
    # All histories distinguished by their actual output words in this experiment.
    assert len({data[2] for data in out.values()})==4
    return out


def coin_test(r, ref, labels, rotation):
    ring = tuple((('atom',name),w) for name,w in zip(labels,(1,2,12)))
    ring = ring[rotation:]+ring[:rotation]
    hits = Counter()
    rows = None
    for depth in range(65):
        c = owner(ring,4)
        order = [n for n,_ in ring]
        i = order.index(c)
        assert dict(ring)[c]==12
        previous, before_previous = order[i-1], order[(i-2)%len(order)]
        src = r['right'](c)
        normal = transfer(r,c)
        # Q seam if the first channel alone merges the two other sites.
        candidate = r['join'](r['right'](r['join'](before_previous,previous)),r['left'](c))
        assert candidate != normal
        record = []
        branches = alternatives(r,ref,ring)
        for key,(mid,out,word) in branches.items():
            source_live = owner(mid,4)==src and owner(mid,8)==r['left'](c)
            tag = owner(out,4)
            candidate_exists = candidate in dict(out)
            assert source_live==(key in (2,3))
            assert (tag==normal)==source_live
            assert (tag==candidate)==(key==1)
            assert candidate_exists==(key==1)
            assert (key!=3) or r['equal'](mid,r['interact'](ring,(1,-1)))
            record.append((key,len(out),source_live,tag==normal,tag==candidate,candidate_exists))
        probabilities = {}
        for model,weights in [('separate',(1,1,1,1)),('shared',(2,0,0,2)),
                              ('I1_off',(2,0,2,0)),('native',(0,0,0,4))]:
            def prob(index):return sum(Fraction(weights[row[0]],4) for row in record if row[index])
            source_p = prob(2)
            joint = sum(Fraction(weights[k],4) for k,_,live,_,target,_ in record if live and target)
            probabilities[model]=dict(P_launch=str(source_p),P_candidate=str(prob(4)),
                P_candidate_given_launch=str(joint/source_p),P_named_seam_given_launch=str(prob(3)/source_p))
        if depth==0: rows = dict(histories=record,probabilities=probabilities)
        else: assert rows==dict(histories=record,probabilities=probabilities)
        hits['same_named_receiver']+=1
        ring=branches[3][1]
    return dict(count=hits['same_named_receiver'],**rows)


def later_steps(r, ref, coord, stop=5):
    # Initial conditions, Q arrival and both absorber addresses are fixed
    # before comparing models. One read per independent copy at the given time.
    start = r['forward'](r['named']((1,2,12)),(1,-1))
    marks = ((0,Fraction(1,3)),(1,Fraction(1,3)),(2,Fraction(1,3)))
    def canonical(state):
        j = next(i for i,(_,w) in enumerate(state) if w&1)
        return state[j:]+state[:j]
    weights = dict(native=(0,0,0,2),shared=(1-1j,0,0,1+1j),
                   separate=(-1j,1,1,1j),I1_off=(1-1j,0,1+1j,0))
    records = {}
    initial = [coord(owner(start,4),m) is not None for m in marks]
    assert initial==[False,False,True]
    before_Q = []
    for k,(mid,nxt,word) in local_branches(r,ref,start).items():
        pre = [coord(owner(mid,4),mark) is not None for mark in marks]
        post = [coord(owner(nxt,4),mark) is not None for mark in marks]
        before_Q.append(dict(action=k,tag_site_before_Q=pre,tag_site_after_Q=post))
    for model,coefficients in weights.items():
        psi = {canonical(start):1}
        history = []
        for step in range(1,stop+1):
            future = defaultdict(complex)
            for state,amp in psi.items():
                for k,(_,nxt,_) in local_branches(r,ref,state).items():
                    future[canonical(nxt)] += coefficients[k]*amp
            psi = {state:amp for state,amp in future.items() if amp}
            mass = lambda z: int(z.real)**2+int(z.imag)**2
            assert sum(mass(z) for z in psi.values())==4**step
            arrivals = [0]*len(marks)
            distinct_B = both_BC = 0
            joint = Counter()
            for state,amp in psi.items():
                tag = owner(state,4)
                local_hits = []
                for j,mark in enumerate(marks):
                    host, = (n for n,_ in state if coord(n,mark) is not None)
                    arrivals[j] += (host==tag)*mass(amp)
                    local_hits.append(host==tag)
                joint["".join(str(int(x)) for x in local_hits)] += mass(amp)
                distinct_B += (local_hits[1] and not local_hits[2])*mass(amp)
                both_BC += (local_hits[1] and local_hits[2])*mass(amp)
            history.append(dict(after_F=step,distinct_named_states=len(psi),
                                occupancy=[str(Fraction(v,4**step)) for v in arrivals],
                                joint_ABC={k:str(Fraction(v,4**step)) for k,v in sorted(joint.items())},
                                B_without_C=str(Fraction(distinct_B,4**step)),
                                B_and_C_same_host=str(Fraction(both_BC,4**step))))
        records[model]=history
    return dict(mark_atoms=[0,1,2],address='1/3',start_hosts=initial,first_step=before_Q,
                sampling='separate terminal snapshots',models=records)


def q03_replay(repo,r,ref):
    # Re-execute the decision at atom 21 with its pinned inputs.
    import tarfile
    import io
    from hashlib import sha256
    with tempfile.TemporaryDirectory() as local:
        data=subprocess.check_output(['git','-C',str(repo),'archive',Q03,'experiments','closure','results'])
        with tarfile.open(fileobj=io.BytesIO(data)) as tf:
            tf.extractall(local,filter='data')
        p=Path(local)
        note=json.loads((p/'closure/inputs/marked_circle_before_i4.json').read_bytes())
        command=[sys.executable,str(p/'experiments/EXP-q03-before-i4/check.py'),'--profile','deep']
        raw=subprocess.check_output(command,cwd=p)
        stored=(p/note['source_stdout']).read_bytes()
        assert json.loads(raw)==json.loads(stored)
        coordinate=runpy.run_path(str(p/'experiments/EXP-q03-collision-counters/check.py'))['coordinate']
        return later_steps(r,ref,coordinate), dict(exact_bytes=raw==stored,archive_sha256=sha256(stored).hexdigest(),
                    reproduced_sha256=sha256(raw).hexdigest(),
                    cases={key:{branch:dict(word=v['word'],arc_edges=v['q4_edges'],
                    absorptions=[[row['tick'],row['absorbed']] for row in v['reads']],
                    final_stock=v['reads'][-1]['stock']) for branch,v in case['branches'].items()}
                    for key,case in note['cases'].items()})


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--tov',type=Path,required=True)
    ap.add_argument('--vm',type=Path,required=True)
    args=ap.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)
        for repo,rev,path in [(args.tov,TOV,'experiments/EXP-r130-crosscheck/r130_reference.py'),
                (args.vm,VM,FLOQUET+'/word_rule.py'),(args.vm,VM,FLOQUET+'/phase_bbn/dynamics/r150_extension.py')]:
            (p/Path(path).name).write_bytes(git_file(repo,rev,path))
        sys.path.insert(0,temp)
        r=runpy.run_path(str(p/'r130_reference.py'))
        ref=runpy.run_path(str(p/'r150_extension.py'))
        coins=coin_test(r,ref,(0,1,2),0)
        for k in range(3):
            assert coins==coin_test(r,ref,(43,17,81),k)
        late,replayed=q03_replay(args.tov,r,ref)
        layers=[set(ref['layer'](7,u)) for u in range(2,7)]
        assert sum(map(len,layers))==len(set.union(*layers))==35
        assert all({ref['canonical'](ref['F_word'](w)) for w in layer}==layer for layer in layers)
        report=dict(native=native_scan(r),coin=coins,renamed_rotations=3,q03=replayed,
                    continuation=late,archived_F_invariant_u_at_L7=dict(layers=5,states=35))
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
