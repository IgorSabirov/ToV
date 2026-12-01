"""Infer the first reversed passage from a local record of incomplete pair readings."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-material-restart'))
from restart import N, RestartSeam


def compatible(read, expected):
    return all(bit is None or bit==want for bit,want in zip(read,expected))


class OfferListener(RestartSeam):
    def __init__(self, payer, energy):
        super().__init__(payer,energy)
        self.incomplete = []
        self.ambiguous = None
        self.last_choices = ()

    def retire(self):
        super().retire()
        self.incomplete.clear()
        self.ambiguous = None
        self.last_choices = ()

    def read_pair(self, bit):
        first = self.first
        mark = super().read_pair(bit)
        if self.origin is not None or self.is_payer or self.ambiguous is not None:
            return mark
        if first is not None and first[0]+1==self.clock:
            read = (first[1],bit)
            if None in read:
                self.incomplete.append((self.clock,read))
            elif mark!='swapped':
                self.incomplete.clear()
        return mark

    def infer_offer_origin(self):
        if self.ambiguous is not None:
            return None
        phase = self.plan[1]
        clean = (self.baseline[phase],self.baseline[(phase+1)%N])
        flipped = clean[::-1]
        windows = self.incomplete + [(self.clock,flipped)]
        choices = []
        for start,(first_tick,_) in enumerate(windows):
            origin = first_tick-self.offer_latency
            if origin<=self.closed_due or origin%(2*N):
                continue
            if all(compatible(read,clean if i<start else flipped) for i,(_,read) in enumerate(windows)):
                choices.append(origin)
        self.last_choices = tuple(choices)
        if len(choices)==1:
            self.incomplete.clear()
            return choices[0]
        self.ambiguous = tuple(choices)
        return None
