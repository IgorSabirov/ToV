"""Compare two q=-1 injections with the same named carriers and recoil gate."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'EXP-contact-recoil'))
from check import decorate, prepare
from model import ARCHIVE, R, absorption_shell, backward, forward, radiation


def transfer(src, dst):
    # Bits 0,2 are right-moving, bits 1,3 are left-moving. dst uses only bits 0,1.
    dn = src.bit_count() - dst.bit_count()
    right_loss = (src & 5).bit_count() - (dst & 5).bit_count()
    return dn, 2*right_loss-dn


def cone_counts(table):
    """Two independent slots, with the joint block accepted iff both slots pass."""
    local = Counter()
    rejected = []
    for src,dst in table.items():
        de,dj = transfer(src,dst)
        for j in range(-2,3):
            margin = 3+de-abs(j+dj)
            outcome = 'timelike' if margin>0 else ('null' if margin==0 else 'spacelike')
            local[outcome] += 1
            if margin<=0:
                rejected.append([src,j,outcome])
    good = local['timelike']
    causal = good+local['null']
    possible = sum(local.values())
    return dict(local=dict(local), rejected_single_slots=rejected,
                eligible_blocks=possible**2, passed_blocks=good**2,
                null_only_blocks=causal**2-good**2, spacelike_blocks=possible**2-causal**2)


def witness(masks, momenta, shell):
    x = prepare(decorate(*masks), [(3,j) for j in momenta])
    y = forward(x, shell_for_cost=shell)
    ei,pi = radiation(x.ring)
    ef,pf = radiation(y.ring)
    de,dj = ei-ef,pi-pf
    bodies = [y.carriers[n] for n,s in y.ring if s&2]
    incoming_bodies = [(3,j) for j in momenta]
    expected_bodies = incoming_bodies
    if len(y.ring)==4:
        table = shell(-1)
        expected_bodies = [(e+de,j+dj) for (e,j),(de,dj) in
                           zip(incoming_bodies, (transfer(m,table[m]) for m in masks),strict=True)]
    # Read the two directed port bits on the final ring, independently of the recoil update.
    hits = [[i for i,(_,label) in enumerate(y.ring) if label & bit] for bit in (4,8)]
    return dict(masks=masks, initial_j=momenta, word=list(R['word'](y.ring)),
                directions=list(map(len,hits)), right_left_hit_positions=hits, carriers=bodies,
                mass_squared=[e*e-j*j for e,j in bodies], transfer=[de,dj],
                transfer_norm=de*de-dj*dj, totals=list(y.totals()),
                local_balance=bodies==expected_bodies,
                conserved=x.totals()==y.totals(),
                inverse=backward(y,shell_for_cost=shell).same(x))


def mass_coefficients(src,dst):
    # Coefficients of (e,j,1) in the change of e²-j² at one seam.
    de,dj = transfer(src,dst)
    return 2*de, -2*dj, de*de-dj*dj


def main():
    tables = {'old':ARCHIVE['shell'], 'absorption':absorption_shell}
    shells = {name:fn(-1) for name,fn in tables.items()}
    counts = {name:cone_counts(table) for name,table in shells.items()}
    archived = json.loads((HERE.parents[1]/'results/RUN-20261130-2544f40d110a/stdout.txt').read_text())
    old, new = counts['old'],counts['absorption']
    mass = {name:{str(m):mass_coefficients(m,t[m]) for m in (3,5)} for name,t in shells.items()}
    ae,aj,b = mass['old']['5']
    required_j = Fraction(-(ae*6+2*b),aj)
    cases = [('33',(3,3),(0,0)), ('55',(5,5),(0,0)),
             ('35',(3,5),(0,0)), ('53',(5,3),(0,0)),
             ('null',(5,5),(0,1)), ('spacelike',(5,5),(0,2))]
    runs = {name:{key:witness(m,j,fn) for key,m,j in cases} for name,fn in tables.items()}
    a,b = runs['old'],runs['absorption']
    expected = {'33':([1,5,7,3],[1,1,11,11]), '55':([1,1,11,11],[1,5,7,3]),
                '35':([1,5,3,11],[1,1,15,3]), '53':([1,1,15,3],[1,5,3,11])}
    checks = dict(
        same_shell_support=set(shells['old'])==set(shells['absorption'])=={1,3,5,7}
            and set(shells['absorption'].values())=={0,1,2,3}
            and all(absorption_shell(q)==ARCHIVE['shell'](q) for q in (-2,0,1)),
        archived_count=old['eligible_blocks']==400 and archived['counts']['decorated']==6400
            and old['passed_blocks']==archived['counts']['changed']==324,
        original_veto=old['rejected_single_slots']==[[5,1,'null'],[5,2,'spacelike']]
            and (old['null_only_blocks'],old['spacelike_blocks'])==(37,39),
        absorption_cone=new['passed_blocks']==new['eligible_blocks']==400
            and all(transfer(i,o)==(1,1) for i,o in shells['absorption'].items()),
        fixed_mass_arithmetic=mass['old']=={'3':(2,2,0),'5':(2,-6,-8)}
            and required_j==Fraction(-2,3) and all(v==(2,-2,0) for v in mass['absorption'].values()),
        full_visible_words=all((a[k]['word'],b[k]['word'])==pair for k,pair in expected.items()),
        mixed_local_readout=all(a[k]['directions']==b[k]['directions']==[1,1]
            and a[k]['right_left_hit_positions']!=b[k]['right_left_hit_positions'] for k in ('35','53')),
        opposite_directions=[a['33']['directions'],b['33']['directions'],a['55']['directions'],b['55']['directions']]
            ==[[2,0],[0,2],[0,2],[2,0]],
        rest_transfers=a['33']['transfer']==[2,-2] and a['55']['transfer']==[2,6]
            and a['55']['transfer_norm']==-32 and a['55']['mass_squared']==[7,7]
            and all(b[k]['transfer']==[2,2] and b[k]['transfer_norm']==0
                    and b[k]['carriers']==[(4,1)]*2 and b[k]['mass_squared']==[15,15] for k in expected),
        cone_boundary_on_full_step=all(len(a[k]['word'])==6 and len(b[k]['word'])==4 for k in ('null','spacelike')),
        conservation_and_named_inverse=all(s['inverse'] and s['conserved'] and s['local_balance']
                                          for group in runs.values() for s in group.values()))
    print(json.dumps(dict(assertions=checks, single_and_double_seam_counts=counts,
                          squared_mass_change_coefficients=mass, required_sum_j_old55=str(required_j),
                          full_steps=runs,dependencies={'numpy':ARCHIVE['np'].__version__,'scipy':ARCHIVE['scipy'].__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('deep','fast'),required=True)
    parser.parse_args()
    raise SystemExit(0 if main() else 1)
