"""A returning rail pair clears one persistent controller; a fresh offer aligns its clock."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-missing-receipt'))
from missing import N, RELAY, ReceiptSeam
from witness import CONTACT


class RestartSeam(ReceiptSeam):
    def __init__(self, payer, energy):
        super().__init__(True, payer, energy, read_both=True)
        self.clock = -1
        self.origin = 0
        self.closed_due = None
        self.offer_latency = None
        self.first = None
        self.wait_seen = False

    def read_pair(self, bit):
        if self.plan is None:
            return None
        phase = self.plan[1]
        if self.clock % N == phase:
            self.first = (self.clock, bit)
        elif (self.first is not None and self.first[0]+1 == self.clock and
              self.first[1] is not None and bit is not None):
            pair = self.first[1], bit
            original = self.baseline[phase], self.baseline[(phase+1) % N]
            self.first = None
            if pair == original:
                return 'clean'
            if pair == original[::-1]:
                return 'swapped'
        return None

    def retire(self):
        self.closed_due = self.origin + CONTACT
        self.origin = None
        self.armed = self.granted = self.sent = self.offered = False
        self.heard_foreign_no = self.wait_seen = False
        self.missing_slot = self.written_at = self.first = None
        self.tail.clear()
        self.grants_heard.clear()
        for log in (*self.replies, *self.reads.values(), *self.sightings.values()):
            log.clear()

    def infer_offer_origin(self):
        inferred = self.clock - self.offer_latency
        if inferred > self.closed_due and inferred % (2*N) == 0:
            return inferred
        return None

    def observe(self, bit):
        self.clock += 1
        mark = self.read_pair(bit)
        if self.origin is None:
            if self.is_payer:
                if self.clock > self.closed_due and self.clock % (2*N) == 0:
                    self.origin = self.clock
                    return 'payer_start'
            elif mark == 'swapped' and self.offer_latency is not None:
                inferred = self.infer_offer_origin()
                if inferred is not None:
                    self.origin = inferred
                    return 'offer_start'
            return None
        age = self.clock-self.origin
        # The cyclic baseline and the payer's price were calibrated once on this matter.
        if self.closed_due is None or age > N:
            super().learn(age, bit)
        if (self.closed_due is None and not self.is_payer and self.offer_latency is None
                and N < age < 2*N and mark == 'swapped'):
            self.offer_latency = age
        if age >= RELAY:
            if mark == 'swapped':
                self.wait_seen = True
            elif self.wait_seen and mark == 'clean':
                self.retire()
                return 'clear'
        return None

    def command(self, physical_pair):
        if self.origin is None or self.clock-self.origin < N:
            return None
        action = super().drive(self.clock-self.origin, physical_pair, False)
        if action == 'relay_no':
            self.wait_seen = True
            self.first = None  # the first pre-swap sample cannot certify the return
        return action

    def contact_due(self):
        return self.origin is not None and self.clock-self.origin == CONTACT
