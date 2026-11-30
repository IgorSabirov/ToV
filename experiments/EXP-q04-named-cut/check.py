"""Read actual named carrier paths and local impulse exchanges on two full steps."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-contact-recoil'))
from model import ARCHIVE, R, State, backward, contact, forward, radiation, transport


def require(value, message):
    if not value:
        raise ValueError(message)


def address(node, originals):
    kind, *children = node
    if kind == 'atom':
        return str(originals[children[0]])
    token = {'v': 'J', 'r': 'R', 'l': 'L'}[kind]
    return token + '(' + ','.join(address(child, originals) for child in children) + ')'


def contact_log(before, after, owners, name):
    """Match the actual tile at I, and test the radiation balance within that tile."""
    rows = []
    successor_owners = {}
    live = dict(after.ring)
    covered = []
    for nodes, active in ARCHIVE['pieces'](before.ring):
        old = [n for n,_ in nodes]
        if all(n in live for n in old):
            new = old
            action = 'held'
        elif len(old) == 2 and active:
            new = [R['join'](*old)]
            action = 'merge'
        else:
            require(len(old) == 1 and active, 'Unexpected changed tile')
            new = [R['left'](old[0]), R['right'](old[0])]
            action = 'split'
        actual = [(n,live[n]) for n in new]
        covered.extend(new)
        if not any(bits & 2 for _,bits in nodes):
            require(list(nodes) == actual, 'Unexpected change away from a carrier')
            continue
        src, = [n for n,bits in nodes if bits & 2]
        dst, = [n for n,bits in actual if bits & 2]
        old_e, old_j = before.carriers[src]
        new_e, new_j = after.carriers[dst]
        old_rad, old_p = radiation(nodes)
        new_rad, new_p = radiation(actual)
        require((new_e-old_e, new_j-old_j) == (old_rad-new_rad, old_p-new_p),
                'Local recoil does not balance radiation')
        owner = owners[src]
        successor_owners[dst] = owner
        rows.append(dict(owner=owner, action=action, sites_in=[name(n) for n in old],
                         sites_out=[name(n) for n in new], src=name(src), dst=name(dst),
                         initial=[old_e,old_j], final=[new_e,new_j], delta_j=new_j-old_j,
                         radiation_j_before_after=[old_p,new_p]))
    require(Counter(covered) == Counter(n for n,_ in after.ring), 'Incomplete contact coverage')
    return sorted(rows, key=lambda row:row['owner']), successor_owners


def cut_log(before, after, owners, name):
    """Rebuild the post-Q ports and register at each named receiver from its two links."""
    rows = []
    delivered = {}
    next_owners = {}
    live = dict(after.ring)
    for i,(u,ubits) in enumerate(before.ring):
        v,vbits = before.ring[(i+1) % len(before.ring)]
        m = R['join'](R['right'](u), R['left'](v))
        require(m in live and live[m] == (ubits&10 | vbits&5), 'Wrong Q receiver or port')
        for src,low,high,mask,sign in ((u,'b1','b2',ubits&10,-1),(v,'a1','a2',vbits&5,1)):
            cargo = {}
            if mask & 3:
                cargo[low] = None   # a1 has no separately assigned momentum
                if low == 'b1':
                    entry = before.carriers[src]
                    delivered[m] = entry
                    next_owners[m] = owners[src]
                    cargo[low] = dict(owner=owners[src], e=entry[0], j=entry[1])
            if mask & 12:
                cargo[high] = dict(e=1,j=sign)
            current = sign * sum(item['j'] for item in cargo.values() if item is not None)
            rows.append(dict(src=name(src), dst=name(m), side=low[0], sign=sign,
                             cargo=cargo, oriented_j=current))
    require(delivered == after.carriers and len(live)==len(before.ring), 'Carrier delivery mismatch')
    counts = Counter(port for row in rows for port in row['cargo'])
    expected = {k:sum(bool(bits & bit) for _,bits in before.ring)
                for k,bit in [('a1',1),('b1',2),('a2',4),('b2',8)]}
    require(all(counts[k]==v for k,v in expected.items()), 'Port census mismatch')
    return sorted(rows, key=lambda row:(row['src'],row['dst'],row['side'])), next_owners


def observe(p, rotate=0, rename=False):
    word = (1,1,13,2,13,2)
    ids = [13-3*i if rename else i for i in range(6)]
    originals = {idx:i for i,idx in enumerate(ids)}
    def name(n):
        return address(n, originals)
    nodes = tuple((('atom',idx),bits) for idx,bits in zip(ids,word,strict=True))
    first, second = nodes[3][0], nodes[5][0]
    state = State(nodes[rotate:]+nodes[:rotate], {first:(3,p),second:(3,-p)})
    owners = {first:3,second:5}
    history = []
    for _ in range(2):
        intermediate = contact(state)
        output = transport(intermediate)
        exchange, after_i = contact_log(state, intermediate, owners, name)
        cuts, owners = cut_log(intermediate, output, after_i, name)
        require(state.totals()==intermediate.totals()==output.totals()==(10,0), 'Total E,P mismatch')
        require(forward(state).same(output) and backward(output).same(state), 'Native round trip failed')
        history.append(dict(contacts=exchange, cuts=cuts, Q_sum=sum(r['oriented_j'] for r in cuts),
                            kinetic=str(intermediate.stress()), sites=len(output.ring)))
        state = output
    return history


def currents(step):
    return {(r['src'],r['dst'],r['side']):r['oriented_j'] for r in step['cuts']}


def measure(profile):
    ps = range(-2,3) if profile=='deep' else (-2,0,2)
    samples = {p:observe(p) for p in ps}
    abc = {key:samples[p] for key,p in [('A',0),('B',2),('C',-2)]}
    a,b,c = (currents(history[0]) for history in abc.values())
    keys_equal = a.keys()==b.keys()==c.keys()
    marked = ('J(2,3)','J(3,4)','b')
    checks = dict(
        same_first_named_cuts=keys_equal,
        first_marked_counter=[x[marked] for x in (a,b,c)]==[1,-1,3],
        affine_identity_at_every_first_cut=keys_equal and all(2*a[k]==b[k]+c[k] for k in a),
        affine_identity_at_each_first_contact=all(row['delta_j']==-1
            for history in abc.values() for row in history[0]['contacts']),
        all_initial_free_sums=all(hist[0]['Q_sum']==4 for hist in samples.values()),
        kinetic_contrast=all(Fraction(hist[0]['kinetic'])==Fraction(5+p*p,2) for p,hist in samples.items()),
        second_contact_impulses=[[row['delta_j'] for row in hist[1]['contacts']]
            for hist in abc.values()]==[[1,-1],[0,0],[1,-1]],
        second_output_sizes=[hist[1]['sites'] for hist in abc.values()]==[6,4,6],
        second_free_sums=[hist[1]['Q_sum'] for hist in abc.values()]==[6,4,6],
        separates_contact_from_transport=all(row['action']=='held' for row in abc['B'][1]['contacts'])
            and any(row['oriented_j'] for row in abc['B'][1]['cuts']),
        rename_and_rotation=all(observe(p,rot,True)==hist for p,hist in samples.items()
                                for rot in (range(6) if profile=='deep' else (1,))),
    )
    receipt = dict(order=['A','B','C'], first_cut=dict(src=marked[0],dst=marked[1],side=marked[2]),
                   oriented_j_first=[x[marked] for x in (a,b,c)],
                   first_carried_j=[next(r['cargo']['b1']['j'] for r in hist[0]['cuts']
                                         if (r['src'],r['dst'],r['side'])==marked) for hist in abc.values()],
                   first_Q_sum=[hist[0]['Q_sum'] for hist in abc.values()],
                   first_kinetic=[hist[0]['kinetic'] for hist in abc.values()],
                   second_contact_delta_j=[[r['delta_j'] for r in hist[1]['contacts']] for hist in abc.values()],
                   second_Q_sum=[hist[1]['Q_sum'] for hist in abc.values()],
                   max_abs_B_plus_C_minus_2A_over_first_cuts=max(abs(b[k]+c[k]-2*a[k]) for k in a),
                   kinetic_B_plus_C_minus_2A=str(sum(Fraction(abc[tag][0]['kinetic'])*coef
                       for tag,coef in [('B',1),('C',1),('A',-2)])), physical_axial_pressure=None)
    return dict(assertions=checks, tested_integer_p=list(ps), histories=abc,
                q10_input=dict(named_cut_momentum=receipt),
                dependencies={'numpy':ARCHIVE['np'].__version__, 'scipy':ARCHIVE['scipy'].__version__})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    result = measure(parser.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
