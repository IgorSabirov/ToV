"""Read-only tentative receipt records, committed by a calibrated material return."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-offer-erasure'))
from listener import N, OfferListener
from confirm import START, classify
from permission import CLEAN, GRANT, OFFER


class ReturnListener(OfferListener):
    def __init__(self, payer, energy):
        super().__init__(payer,energy)
        self.return_latency = None
        self.previous_mark = None
        self.current_mark = None
        self.pair_head = None
        self.pending = {}

    def retire(self):
        super().retire()
        self.pending.clear()
        self.previous_mark = self.current_mark = self.pair_head = None

    def read_pair(self, bit):
        head = self.first
        mark = super().read_pair(bit)
        if head is not None and head[0]+1==self.clock:
            self.previous_mark, self.current_mark = self.current_mark,(self.clock,mark)
            self.pair_head = head
        return mark

    def register(self, tick, bit):
        phase = self.plan[1]
        if tick%N!=phase or classify(bit,self.baseline[phase])!='YES':
            return
        for origin,record in self.pending.items():
            age = tick-origin
            if age in OFFER and age>=OFFER.start+4:
                record['offers'].append(age)
            if age in GRANT and age>=GRANT.start+4 and record['offers']:
                record['grants'].append(age)

    def infer_offer_origin(self):
        origin = super().infer_offer_origin()
        if not self.pending and self.ambiguous and len(self.ambiguous)>1:
            self.pending = {o:{'offers':[],'grants':[]} for o in self.ambiguous}
            for end,bits in self.incomplete:
                self.register(end-1,bits[0])
            first_tick,first_bit = self.pair_head
            self.register(first_tick,first_bit)
        return origin

    def observe(self, bit):
        event = super().observe(bit)
        returned = (self.current_mark==(self.clock,'clean') and
                    self.previous_mark==(self.clock-N,'swapped'))
        if (self.closed_due is None and self.offer_latency is not None and
                self.return_latency is None and CLEAN.start<=self.clock<START and returned):
            self.return_latency = self.clock
        if not self.pending:
            return event
        self.register(self.clock,bit)
        if not returned or self.return_latency is None:
            return event
        origin = self.clock-self.return_latency
        if origin not in self.pending:
            return event
        record = self.pending[origin]
        self.origin = origin
        self.reads['offer'][:] = record['offers']
        self.grants_heard[:] = record['grants']
        self.offered = bool(record['offers'])
        self.armed = self.granted = self.offered and bool(record['grants'])
        self.pending.clear()
        self.incomplete.clear()
        self.ambiguous = None
        return 'offer_start'
