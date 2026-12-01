"""Independent dense two-pass QD reconstruction. No state lookup by mask or time."""
from itertools import product
from model import local_step


def reflect(w):
    return ((w & 5) << 1) | ((w & 10) >> 1)


def from_left(w):
    # Four transitions for each spectator-lane value. Read the individual ports.
    a, b, c, d = (bool(w & (1 << i)) for i in range(4))
    if a == b:
        return w
    if a:
        if d:
            return 2 | 4 | (8 if c else 0)
        return w | 8
    if c:
        return w & ~4
    return 1 | (4 if d else 0)


def from_right(w):
    return reflect(from_left(reflect(w)))


def check_local_law():
    for left, center, right in product(range(16), repeat=3):
        applied = from_left(center) if left & 3 == 3 else center
        applied = from_right(applied) if right & 3 == 3 else applied
        words = {x:w for x,w in enumerate((left,center,right)) if w}
        _, _, after = local_step(words, {})
        assert applied == after.get(1,0)


class Dense:
    def __init__(self, words, tags, length, offset):
        self.words = [0] * length
        self.offset = offset
        self.tags = dict(tags)
        for x,w in words.items():
            self.words[x+offset] = w

    def check(self, words, tags):
        observed = {i-self.offset:w for i,w in enumerate(self.words) if w}
        assert observed == words and self.tags == tags
        if self.offset:  # enforce vacuum at the padded ends of the line
            assert self.words[:2] == self.words[-2:] == [0,0]

    def advance(self, sparse_d):
        w = self.words
        n = len(w)
        first = [from_left(v) if w[i-1]&3==3 else v for i,v in enumerate(w)]
        second = [from_right(v) if first[(i+1)%n]&3==3 else v for i,v in enumerate(first)]
        assert {i-self.offset:v for i,v in enumerate(second) if v} == sparse_d
        for label,(x,lane) in self.tags.items():
            i = x+self.offset
            # When the two matter carriers meet, the collision fixes both ports.
            if (w[i]&3) != 3:
                lane = second[i]&3
                assert lane in (1,2)
            next_i = (i-1)%n if lane==1 else i
            self.tags[label] = next_i-self.offset, lane
        self.words = [(v&10)|(second[(i+1)%n]&5) for i,v in enumerate(second)]
