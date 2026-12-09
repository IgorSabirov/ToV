"""A local veto relay on the calibrated Q rail."""
from dataclasses import dataclass
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-confirm'))
from confirm import N, SEAMS, SLOT, START, Receiver

RELAY = START + SEAMS * SLOT
CONTACT = 768


@dataclass
class Witness(Receiver):
    restore_laps = 1
    heard_foreign_no: bool = False
    written_at: int | None = None

    def learn(self, tick, sample):
        if tick < RELAY:
            super().learn(tick, sample)
            if tick >= START and self.armed:
                slot = (tick - START) // SLOT
                receipts = self.replies[slot]
                if slot != self.plan[0] and receipts:
                    last_tick, _, verdict = receipts[-1]
                    if last_tick == tick and verdict == 'NO':
                        self.heard_foreign_no = True
            return
        if self.plan is None or sample is None:
            return
        phase = tick % N
        start = self.plan[1]
        if phase in (start, (start + 1) % N) and sample != self.baseline[phase]:
            self.granted = False

    def wants_relay(self):
        return self.heard_foreign_no

    def drive(self, tick, pair, veto_sender):
        if tick < RELAY:
            return super().drive(tick, pair, veto_sender)
        if not self.wants_relay() or tick % N != self.plan[1]:
            return None
        phase = self.plan[1]
        baseline = (self.baseline[phase], self.baseline[(phase+1) % N])
        if tick < RELAY + N and pair == baseline:
            self.written_at = tick
            return 'relay_no'
        if self.written_at is not None and tick == self.written_at + self.restore_laps * N:
            assert pair == baseline[::-1]
            return 'restore_relay'
        return None
