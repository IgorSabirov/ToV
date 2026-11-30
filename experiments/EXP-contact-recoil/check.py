"""Exact integer checks for a carrier that can veto a subsequent named ADD contact."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json

from model import ARCHIVE, R, State, absorption_shell, backward, contact, forward, radiation


def prepare(word, values=None):
    ring = R['named'](word)
    names = [n for n,s in ring if s & 2]
    if values is None:
        budget = len(word) + ARCHIVE['ledger']['n4'](word)
        base, remainder = divmod(budget, len(names))
        values = [(base+int(i<remainder), 0) for i in range(len(names))]
    return State(ring, dict(zip(names,values,strict=True)))


def decorate(a,b):
    return (1,1,1|((a&3)<<2),2|(a&12),1|((b&3)<<2),2|(b&12))


def snapshot(s):
    return dict(word=R['word'](s.ring), carriers_in_ring_order=[s.carriers[n] for n,v in s.ring if v&2],
                total=s.totals(), kinetic_Txx=str(s.stress()))


def exact_check(s):
    y = forward(s)
    return (s.totals()==y.totals() and backward(y).same(s) and
            forward(backward(s)).same(s) and contact(contact(s)).same(s))


def history(s):
    t = forward(s)
    return [s, t, forward(t)]


def rename(name):
    if name[0]=='atom':
        return ('atom',-2*name[1]+7)
    return (name[0],*(rename(v) for v in name[1:]))


def reindex(s):
    rotated = s.ring[2:]+s.ring[:2]
    return State(tuple((rename(n),v) for n,v in rotated), {rename(n):c for n,c in s.carriers.items()})


def main(profile):
    seen = Counter()
    for length in range(1, (4 if profile=='deep' else 3)+1):
        for w in product(range(16), repeat=length):
            if not any(v&2 for v in w):
                continue
            s = prepare(w)
            seen['small_words'] += 1
            seen['small_failures'] += not exact_check(s)
    for a,b in product(range(16),repeat=2):
        for p1,p2 in product(range(-2,3),repeat=2):
            s = prepare(decorate(a,b),[(3,p1),(3,p2)])
            y = contact(s)
            seen['decorated'] += 1
            seen['changed'] += len(y.ring)!=6
            seen['decorated_failures'] += not exact_check(s)

    witnesses = {}
    for a,b in product((3,5),repeat=2):
        s = prepare(decorate(a,b))
        y = forward(s)
        ei,pi = radiation(s.ring)
        ef,pf = radiation(y.ring)
        witnesses[f'{a},{b}'] = dict(after=snapshot(y), transfer=(ei-ef,pi-pf),
                                     transfer_norm=(ei-ef)**2-(pi-pf)**2)
    low = witnesses['3,3']
    high = witnesses['5,5']
    low_ring, high_ring = (forward(prepare(decorate(m,m))).ring for m in (3,5))
    def matter(ring):
        return tuple((n,s&3) for n,s in ring)
    visible_match = R['equal'](matter(low_ring),matter(high_ring))

    a,b = (history(prepare(decorate(3,3),[(3,p),(3,-p)])) for p in (-2,2))
    same_until_probe = all(R['equal'](sa.ring,sb.ring) and sa.totals()==sb.totals()
                           and sa.stress()==sb.stress() and sorted(sa.carriers.values())==sorted(sb.carriers.values())
                           for sa,sb in zip(a[:2],b[:2]))
    separate_block = (0,1,5,6,1,1,1)
    separate = prepare(separate_block*2,[(7,6),(7,-6)])
    partly_accepted = contact(separate)
    old_table = ARCHIVE['shell'](-1)
    alternative = absorption_shell(-1)
    def directions(mask):
        return (int(bool(mask&1))+int(bool(mask&4)),int(bool(mask&2))+int(bool(mask&8)))
    def pure(i,o):
        losses = tuple(x-y for x,y in zip(directions(i),directions(o)))
        return losses in ((1,0),(0,1))
    checks = dict(
        exact_small_domain=seen['small_words']>0 and seen['small_failures']==0,
        exact_full_contact_domain=seen['decorated']==6400 and 0<seen['changed']<6400
                                  and seen['decorated_failures']==0,
        same_named_matter=visible_match and R['cyclic'](R['word'](low_ring))!=R['cyclic'](R['word'](high_ring)),
        null_transfer=low['transfer']==(2,-2) and low['transfer_norm']==0,
        spacelike_increment=high['transfer']==(2,6) and high['transfer_norm']==-32 and
                            high['after']['carriers_in_ring_order']==[(4,3)]*2,
        mixed_preparations=all(witnesses[k]['transfer']==(2,2) for k in ('3,5','5,3'))
                           and witnesses['3,5']['after']['word']!=witnesses['5,3']['after']['word'],
        pressure_under_particle_dictionary=low['after']['kinetic_Txx']=='5/2' and high['after']['kinetic_Txx']=='13/2',
        same_visible_probe=same_until_probe and a[1].stress()==Fraction(9,2),
        feedback_without_reset=R['word'](a[2].ring)==(5,5,8,7,0,3) and R['word'](b[2].ring)==(5,5,3,3)
                              and all(backward(backward(h[2])).same(h[0]) for h in (a,b)),
        disjoint_blocks=len(partly_accepted.ring)==13 and sorted(partly_accepted.carriers.values())==[(7,6),(8,-3)]
                        and exact_check(separate),
        rename_and_rotation=all(forward(reindex(s)).same(reindex(forward(s))) for s in (a[0],a[1],b[1],separate)),
        alternative_injection=len(set(alternative.values()))==4 and all(pure(i,o) for i,o in alternative.items())
                              and [i for i,o in old_table.items() if not pure(i,o)]==[5])
    print(json.dumps(dict(assertions=checks,counts=seen,reference_witnesses=witnesses,
                          two_closed_orbits=[[snapshot(s) for s in h] for h in (a,b)],
                          independent_blocks=snapshot(partly_accepted),alternative_q_minus_one=alternative,
                          dependencies={'numpy':ARCHIVE['np'].__version__, 'scipy':ARCHIVE['scipy'].__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
