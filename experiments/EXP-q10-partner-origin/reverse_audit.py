"""Identify the b1 actually present by undoing the native transitions from a snapshot."""
import argparse
import json
from pathlib import Path

from origin import readout
from arrival import State, TABLES, contact, owners_at_I, owners_at_Q, prepare, transport


def name(tree):
    if tree[0]=='atom':
        return tuple(tree)
    return (tree[0],*(name(child) for child in tree[1:]))


def origins(row):
    stop,d,a,b,j,k,table,idx = row['ref']
    ring = tuple((name(n),word) for n,word,_ in row['ring'])
    carriers = {name(n):tuple(carrier) for n,_,carrier in row['ring'] if carrier is not None}
    current = State(ring,carriers)
    reader, observed = (ring[0][0],1), (ring[0][0],2)
    for h in range(stop,-1,-1):
        if h%2:
            previous = transport(current,inverse=True)
            mapping = owners_at_Q(previous,current)
        else:
            previous = contact(current,shell_for_cost=TABLES[table])
            mapping = owners_at_I(previous,current)
        inverse = {dest:src for src,dest in mapping.items()}
        reader,observed = inverse[reader],inverse[observed]
        current = previous
    if a >= 0:
        word = readout.spatial['setup'](d,(a,b))[0]
    else:
        word = [w | (8 if b & (1<<i) else 0) for i,w in enumerate((1,1,1,2,1,2))]
    initial = prepare(word,[(3,j),(3,k)])
    labels = row['labels']
    def initial_name(atom):
        return ('atom',labels[atom[1]])
    expected = State(tuple((initial_name(n),w) for n,w in initial.ring),
                     {initial_name(n):v for n,v in initial.carriers.items()})
    assert current.same(expected) and reader == (tuple(row['reader']),1)
    actual = observed[0]
    assert observed[1] == 2 and (actual==tuple(row['target'])) == row['truth']
    return dict(h=stop,initial_word=word,labels=labels,reader=reader[0],target=row['target'],
                encountered_initial_b1=actual,truth=row['truth'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stdout',type=Path)
    data = json.loads(parser.parse_args().stdout.read_text())
    reports = [dict(scope=item['scope'],distances=item['distances'],
                    traces=[origins(row) for row in item['pair']])
               for item in data['witnesses']['examples']]
    print(json.dumps(reports,indent=2))
