"""One calibration. Named structures and native local words are kept as distinct fields."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ORIGIN = HERE.parent/'EXP-q10-partner-origin'
sys.path.insert(0, str(ORIGIN))
from origin import Reader, fit_origin, names_key, readout
from arrival import State, TABLES, prepare

LABELS = tuple(range(6))
NEW_SPINS = ((2,-1),(-1,2),(2,-2),(-2,2))
LONG_MASKS = ((0,0),(1,1),(3,3),(1,3),(3,1),(5,5),(8,8),(9,9),(1,8),(8,1))
OLD_SPINS = ((0,0),(-2,0),(0,-2),(-1,1),(1,-1),(-1,-1),(1,1),(2,2),(-2,-2))


def initial_word(d, masks, background=(0,0)):
    word, left, right = readout.spatial['setup'](d, masks)
    outside = sorted(set(range(6)) - {left,left+1,right,right+1})
    for i, radiation in zip(outside,background,strict=True):
        word[i] |= radiation << 2
    return tuple(word)


def query(cells, target, reader):
    _, word, carrier = cells[0]
    if not word & 2:
        return None
    remote = cells[2 % len(cells)]
    assert word & 1 and bool(remote[1]&2)==(remote[2] is not None)
    return (names_key(readout.window(cells,2),target,reader), carrier[1],
            None if remote[2] is None else remote[2][1], bool(remote[1]&8), word)


@lru_cache(maxsize=65536)
def with_word(names,word):
    # Two extra structural slots give two units of distance per disagreeing native bit.
    return f'{names}/{int(bool(word&4))}/{int(bool(word&8))}'


class Forecast:
    def __init__(self):
        old,_ = fit_origin()
        rows, period = readout.orbit()
        assert period==(0,576)
        training = {}
        for cells,t,truth in rows:
            key = query(cells,t,('atom',4))
            if key is None:
                assert not truth
                continue
            names,j,remote,bit,word = key
            assert not bit and not word&8
            assert training.setdefault((with_word(names,word),j,remote),truth)==truth
        self.control = Reader(old)
        self.word_model = Reader(training)
        self.training_size = len(training)
        for cells,t,y in rows:
            assert self.predict(query(cells,t,('atom',4)))[0] is y

    @lru_cache(maxsize=131072)
    def predict(self,key):
        if key is None:
            return False,False,False
        names,j,remote,bit,word = key
        old = self.control.predict(key[:4])[0]
        distance_only = self.word_model.predict((with_word(names,word),j,remote,bit))[0]
        guess = None if distance_only is None else distance_only ^ bool(word&8)
        return guess, distance_only, old


def observations(prep,end,*,marked,labels=LABELS,offset=0):
    d,word,momenta,energies,table = prep
    initial = prepare(word,list(zip(energies,momenta,strict=True)))
    atoms = [('atom',i) for i in labels]
    ring = tuple(zip(atoms,word,strict=True))
    state = State(ring[offset:]+ring[:offset],{atoms[n[1]]:v for n,v in initial.carriers.items()})
    readers = [(atoms[4-d],1),(atoms[4],1)]
    original = tuple(r[0] for r in readers)
    targets = (atoms[5], atoms[5-d])
    tags = [(t,2) for t in targets] if marked else []
    parity = [False,False]
    for h in range(end+1):
        phase = 'Q' if h%2 else 'I'
        state,move = readout.spatial['step'](state,phase,TABLES[table])
        readers = [move[r] for r in readers]
        if marked:
            tags = [move[t] for t in tags]
        for idx,(reader,_) in enumerate(readers):
            start = next(i for i,(n,_) in enumerate(state.ring) if n==reader)
            cells = tuple((n,w,state.carriers.get(n)) for n,w in state.ring[start:]+state.ring[:start])
            owner = truth = None
            if marked:
                owner = tags[idx][0]
                truth = owner==reader
                parity[idx], gate = readout.spatial['read_partner'](parity[idx],phase,cells[0][1])
                assert gate==truth
            yield h,idx,cells,targets[idx],original[idx],owner,truth


def blind_preparations():
    return [(2,initial_word(2,(8,9)),(2,-1),(3,3),'A'),
            (3,initial_word(3,(9,0)),(-2,2),(3,3),'B'),
            (2,initial_word(2,(3,1),(1,0)),(0,0),(3,3),'A'),
            (3,initial_word(3,(1,1),(3,0)),(0,0),(3,3),'A')]


def blind_rows(model):
    output = []
    for prep in blind_preparations():
        count = [0,0]
        for h,idx,cells,t,r,_,_ in observations(prep,96,marked=False):
            key = query(cells,t,r)
            if key is not None and count[idx]<8:
                output.append(dict(prep=prep,h=h,reader=idx,key=key,prediction=model.predict(key)[0]))
                count[idx]+=1
            if count==[8,8]:
                break
        assert count==[8,8]
    return output


if __name__=='__main__':
    import json
    print(json.dumps(blind_rows(Forecast()),indent=2))
