"""Native post-arrival history and one single-quantum intervention."""
from fractions import Fraction
from pathlib import Path
import sys

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP/'EXP-q10-local-arrival'))
from arrival import ARCHIVE, R, TABLES, State, contact, owners_at_I, owners_at_Q, prepare, source, transport


def body(energy, momentum):
    return Fraction((energy-momentum)**2, 16*energy)


def local(x, n):
    w = dict(x.ring)[n]
    reg = x.carriers.get(n)
    return dict(name=n, word=w, right=int(bool(w&4)), left=int(bool(w&8)), carrier=reg,
                plus_kk=str(Fraction(bool(w&8),4) + (body(*reg) if reg is not None else 0)))


def shell_at_parent(x, parent, law):
    records = []
    def audit(block, ring, policy):
        active = iter(nodes for nodes,enabled in block if enabled)
        def record(cost):
            nodes = next(active)
            mapping = law(cost)
            if any(name==parent for name,_ in nodes):
                emitted = nodes[0][1] >> 2
                reverse = {out:src for src,out in mapping.items()}
                records.append(dict(cost=cost, parent_radiation_mask=emitted,
                                    child_mask=reverse.get(emitted)))
            return mapping
        return ARCHIVE['block_step'](block,ring,policy,shell_for_cost=record)
    ARCHIVE['contact'](x.ring,'middle',step=audit)
    return records


def history(d, table, *, cancel=False, photon=False, horizon=24):
    word = [1]*6
    for i in (4-d, 4):
        word[i:i+2] = [5,2]
    x = prepare(word, [(3,0)]*2)
    sender, reader = (x.ring[5-d][0],2),(x.ring[4][0],1)
    rows = []
    hit = None
    reaction = None
    for h in range(horizon+1):
        is_i = h%2==0
        y = contact(x,shell_for_cost=TABLES[table]) if is_i else transport(x)
        assert x.totals() == y.totals()
        mapping = owners_at_I(x,y) if is_i else owners_at_Q(x,y)
        old_sender,old_reader = sender,reader
        sender,reader = mapping[sender],mapping[reader]
        n,m = sender[0],reader[0]
        if cancel and h==0:
            carriers = y.carriers.copy()
            carriers[n] = (carriers[n][0],0)
            y = State(y.ring,carriers)
        common = n==m
        if hit is None and common:
            assert not is_i
            hit = h
            if photon:
                totals = y.totals()
                assert not dict(y.ring)[m] & 4
                y = State(tuple((a,(w|4) if a==m else w) for a,w in y.ring),y.carriers.copy())
                assert y.totals()==tuple(t+1 for t in totals)
        if hit is not None and h==hit+1:
            assert is_i and old_sender[0]==old_reader[0]
            old = old_sender[0]
            if n!=m:
                assert (m,n)==(R['left'](old),R['right'](old))
            reaction = dict(shell=shell_at_parent(x,old,TABLES[table]),parent=local(x,old),post=[local(y,a) for a in dict.fromkeys((m,n))],
                            action='split' if m!=n else 'same site')
        e,j,p = source(y)
        kk = e-2*j+p
        assert sum(Fraction(local(y,a)['plus_kk']) for a,_ in y.ring)==kk
        rows.append(dict(h=h,phase='I' if is_i else 'Q',common=common,source=local(y,n),
                         reader=local(y,m),global_kk=str(kk),length=len(y.ring)))
        x = y
    if hit is None or reaction is None:
        raise ValueError('No complete first encounter')
    end = next(row['h'] for row in rows[hit:] if not row['common'])
    return rows,dict(hit=hit,end=end,following_I=reaction)
