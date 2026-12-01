"""Local port rules of the added six-cell receiver. Particles are represented by bits."""
from dataclasses import dataclass


def trap(occupied_ahead, modes):
    # (incoming, stored, ready witness, outward witness)
    if occupied_ahead:
        if modes == (1, 0, 1, 0):
            return (0, 1, 0, 1)
        if modes == (0, 1, 0, 1):
            return (1, 0, 1, 0)
    return modes


@dataclass
class Cell:
    stored: int = 0
    ready: int = 1
    incoming: int = 0


class Receiver:
    def __init__(self, depth=6, two_layers=False):
        self.cells = [Cell() for _ in range(depth)]
        self.backstop = 1
        self.two_layers = two_layers

    def step(self, word):
        # Exchange the occupied A1 lane with the mouth of the inward track,
        # at the B2-bearing contact. Right-moving witness leads have vacuum upstream.
        mouth = self.cells[0]
        if word & 8:
            word, mouth.incoming = (word & ~1) | mouth.incoming, word & 1
        signals, overflow = self.advance()
        if self.two_layers:
            more, extra = self.advance()
            signals = tuple(a+b for a,b in zip(signals,more))
            overflow += extra
        return word, signals, overflow

    def advance(self):
        old = [cell.stored for cell in self.cells]
        upstream = 0
        signals = []
        for i, (cell, ahead) in enumerate(zip(self.cells, old[1:] + [self.backstop])):
            through, cell.stored, cell.ready, witness = trap(
                ahead, (cell.incoming, cell.stored, cell.ready, 0)
            )
            cell.incoming, upstream = upstream, through
            signals.append(witness)
        return tuple(signals), upstream
