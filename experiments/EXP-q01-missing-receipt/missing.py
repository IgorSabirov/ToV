"""Local decision on four erased receipt samples in a completed slot."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-local-witness'))
from witness import N, RELAY, SLOT, START, Witness


class ReceiptSeam(Witness):
    restore_laps = 2
    missing_slot = None

    def learn(self, tick, sample):
        super().learn(tick, sample)
        if not self.armed or not START <= tick < RELAY:
            return
        slot, offset = divmod(tick-START, SLOT)
        if offset == SLOT-1:
            verdicts = [verdict for _, _, verdict in self.replies[slot]]
            if verdicts == ['ERASURE'] * 4:
                self.missing_slot = slot
                self.granted = False

    def wants_relay(self):
        return self.missing_slot is not None or super().wants_relay()

    def drive(self, tick, pair, veto_sender):
        # The writer can undo its swap by its own timer while its input is erased.
        if self.written_at is not None and tick == self.written_at + self.restore_laps*N:
            return 'restore_relay'
        return super().drive(tick, pair, veto_sender)
