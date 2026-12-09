"""Indistinguishability of prepared carrier identity from the reader's current name."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import runpy
import sys

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(EXP/'EXP-q10-local-arrival'))
from arrival import R, State, TABLES, prepare

prior = runpy.run_path(str(EXP/'EXP-q10-partner-memory/check.py'))
step, read_partner, setup = (prior[k] for k in ('step','read_partner','setup'))


def map_atoms(name, rename):
    if name[0] == 'atom':
        return ('atom',rename(name[1]))
    return (name[0],*(map_atoms(child,rename) for child in name[1:]))


def canonical(name, anchors):
    # Assign a distinct slot to each supplied anchor, then to other atoms in tree order.
    labels = {atom[1]:index for index,atom in enumerate(anchors)}
    return map_atoms(name,lambda value:labels.setdefault(value,len(labels)))


def samples(distance, masks, momenta, table, horizon, *, labels=tuple(range(6)), offset=0):
    word,left,right = setup(distance,masks)
    initial = prepare(word,[(3,j) for j in momenta])
    atoms = [('atom',value) for value in labels]
    ring = tuple(zip(atoms,word,strict=True))
    state = State(ring[offset:]+ring[:offset],
                  {atoms[n[1]]:v for n,v in initial.carriers.items()})
    seams = [(atoms[pos],atoms[pos+1]) for pos in (left,right)]
    readers = [(a,1) for a,b in seams]
    carriers = [(b,2) for a,b in seams]
    bits = [False,False]
    for h in range(horizon+1):
        phase = 'Q' if h%2 else 'I'
        state,owners = step(state,phase,TABLES[table])
        readers = [owners[p] for p in readers]
        carriers = [owners[p] for p in carriers]
        words = dict(state.ring)
        for idx,(reader,_) in enumerate(readers):
            other = 1-idx
            a,b = seams[idx]
            target_a,target_b = seams[other]
            local = words[reader]
            actual = carriers[other][0] == reader
            occupied = bool(local & 2)
            assert occupied == (actual or carriers[idx][0]==reader)
            bits[idx],gate = read_partner(bits[idx],phase,local)
            assert gate == actual
            yield dict(h=h,phase=phase,reader_index=idx,local_name=reader,
                       anchors=(target_b,a,b,target_a), local_word=local,
                       carrier=state.carriers.get(reader),occupied=occupied,
                       target_now=carriers[other][0],own_b1_now=carriers[idx][0],
                       actual=actual,memory_gate=gate)


def focused(table,offset,outer,swap):
    labels = list(range(6))
    if swap:
        x,y = swap
        labels[x],labels[y] = labels[y],labels[x]
    labels = tuple(outer[n] for n in labels)
    wanted = {0,3,9,17,27,59,291}
    rows = {r['h']:r for r in samples(3,(1,1),(0,0),table,291,labels=labels,offset=offset)
            if r['reader_index']==1 and r['h'] in wanted}
    # The two named seam joints actually form at I0.
    at0 = rows[0]
    target,reader,own,other_a = at0['anchors']
    seam_names = (R['join'](other_a,target),R['join'](reader,own))
    assert (at0['target_now'],at0['local_name']) == seam_names
    return rows,seam_names


def query(row):
    return row['local_name'],row['anchors'][0]


def local_fields(row):
    return row['phase'],row['local_word'],row['carrier']


def verify_witnesses(profile):
    witnesses = {}
    counts = Counter()
    permutations = [tuple(range(6)),(47,12,88,3,51,20)] if profile=='deep' else [tuple(range(6))]
    for table,offset,outer in product(TABLES,range(6) if profile=='deep' else [0],permutations):
        ref,joints = focused(table,offset,outer,None)
        for key,h0,h1,swap in [('first',27,59,(1,3)),('both_seams',3,291,(0,3))]:
            other,other_joints = focused(table,offset,outer,swap)
            a,b = ref[h0],other[h1]
            assert a['occupied'] and b['occupied'] and a['actual'] and not b['actual']
            assert query(a)==query(b) and local_fields(a)==local_fields(b)
            assert a['anchors'][1]==b['anchors'][1]
            if key=='both_seams':
                assert a['anchors']==b['anchors'] and joints==other_joints
            counts[key] += 1
            if key not in witnesses:
                witnesses[key] = dict(preparation=[1,5,2,1,5,2],table=table,
                    swap_before_I0=swap,original_first=a,original_second=ref[h1],
                    relabelled_second=b,original_seam_joints=joints,relabelled_seam_joints=other_joints)
    return counts,witnesses


def census(profile):
    # Key masks 1 (foreign), 2 (prepared partner), 3 (both outcomes possible).
    groups = {k:{} for k in ('names_mod_renaming','rich_mod_renaming','rich_mod_renaming_same_h','rich_literal','rich_literal_same_h')}
    first_at_stage = {}
    literal_witness = None
    positive = 0
    total = 0
    seen_occupied = 0
    impulses = range(-2,3) if profile=='deep' else (-1,0,1)
    horizon = 24 if profile=='deep' else 12
    for d,a,b,j,k,table in product((2,3),(1,3,5,7),(1,3,5,7),impulses,impulses,TABLES):
        for r in samples(d,(a,b),(j,k),table,horizon):
            total += 1
            if not r['occupied']:
                continue
            seen_occupied += 1
            positive += int(r['actual'])
            name,anchors = r['local_name'],r['anchors']
            aux = local_fields(r)
            exact = (name,anchors,aux)
            keys = dict(names_mod_renaming=canonical(name,anchors[:1]),
                        rich_mod_renaming=(canonical(name,anchors),aux),
                        rich_literal=exact,rich_literal_same_h=(exact,r['h']))
            keys['rich_mod_renaming_same_h'] = (keys['rich_mod_renaming'],r['h'])
            at_stage = keys['rich_literal_same_h']
            if at_stage not in first_at_stage:
                first_at_stage[at_stage] = (r['actual'], (d,a,b,j,k,table,r['reader_index']))
            else:
                old_answer,old_run = first_at_stage[at_stage]
                if old_answer != r['actual'] and (literal_witness is None or r['h'] < literal_witness['h']):
                    literal_witness = dict(h=r['h'],name=name,anchors=anchors,local_fields=aux,
                        run_fields=['distance','left_mask','right_mask','left_j','right_j','table','reader_index'],
                        first_run=old_run,first_answer=old_answer,second_run=(d,a,b,j,k,table,r['reader_index']),
                        second_answer=r['actual'])
            flag = 2 if r['actual'] else 1
            for mode,key in keys.items():
                labels = groups[mode]
                labels[key] = labels.get(key,0) | flag
    assert total==(80000 if profile=='deep' else 14976)
    return dict(all_samples=total,occupied_samples=seen_occupied,with_partner=positive,literal_same_h_example=literal_witness,
                key_classes={mode:dict(total=len(labels),opposite_answers=sum(v==3 for v in labels.values()))
                             for mode,labels in groups.items()})


def main(profile):
    counts,witnesses = verify_witnesses(profile)
    print(json.dumps(dict(assertions=dict(exact_input_collision=True,
        both_seams_fixed_in_strong_witness=True,occupied_and_local_fields_identical=True,
        memory_crosscheck=True,reachable_relabelled_histories=True),
        representation_counts=counts,witnesses=witnesses,census=census(profile),profile=profile,
        physical_optical_measurements=None),indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['deep','fast'])
    main(parser.parse_args().profile)
