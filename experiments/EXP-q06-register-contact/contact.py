"""Named-state dynamics for the two independent rings, the inserted cell and the attached cell."""
import sys
from pathlib import Path

EXPERIMENTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPERIMENTS / "EXP-q06-native-phase-trigger"))
import trigger

add, EPS = trigger.add, trigger.EPS
PREPS = ("00", "10", "01", "11")
READS = (18, 19, 22)


def cycle():
    start = ((("atom", 100), 1), (("atom", 101), 0))
    states = [start]
    for _ in range(3):
        states.append(add.forward(states[-1], EPS))
    assert len({add.canonical(s) for s in states}) == 4
    assert add.equal(add.forward(states[-1], EPS), start)
    return states


def local_step(host, cell, connected):
    # The cell belongs to the sole b2. The guard uses its word and its right neighbour.
    if connected and trigger.reporter_neighbour(host) == (9, 4):
        cell = add.forward(cell, EPS)
    return add.forward(host, EPS), add.forward(cell, EPS)


def undo(host, cell, connected):
    host = add.backward(host, EPS)
    cell = add.backward(cell, EPS)
    if connected and trigger.reporter_neighbour(host) == (9, 4):
        cell = add.backward(cell, EPS)
    return host, cell


def host_tracks():
    tracks = {}
    for prep in PREPS:
        state = trigger.seed(8, *map(int, prep))
        tracks[prep] = [state]
        for _ in range(max(READS)):
            state = add.transport(add.interact(state, EPS), 2)
            tracks[prep].append(state)
    return tracks


def frames(tracks, orbit):
    """Propagate all columns separately, keep the full named endpoint kets for interference."""
    readouts, basis_rows = {}, []
    for prep, history in tracks.items():
        for j, initial_cell in enumerate(orbit):
            for connected in (False, True):
                host, cell = history[0], initial_cell
                last_index = j
                for t, host_target in enumerate(history[1:], 1):
                    before = host, cell
                    host, cell = local_step(host, cell, connected)
                    restored = undo(host, cell, connected)
                    assert all(add.equal(s, r) for s, r in zip(before, restored))
                    assert add.equal(host, host_target)
                    index, = (k for k, s in enumerate(orbit) if add.equal(cell, s))
                    previous = history[t-1]
                    event = any((w, previous[(i+1) % len(previous)][1]) == (9, 4)
                                for i, (_, w) in enumerate(previous))
                    assert index == (last_index+1+int(connected and event)) % 4
                    basis_rows.append([prep, t, int(connected), j, last_index, index, int(event)])
                    last_index = index
                    if t in READS:
                        col = (add.canonical(host), add.canonical(cell))
                        readouts.setdefault((prep, t, connected), []).append(col)
    return readouts, basis_rows


def insert(host, cell, cut, start):
    rotated = cell[start:] + cell[:start]
    return host[:cut+1] + rotated + host[cut+1:]


def atom_ids(name):
    if name[0] == "atom":
        return {name[1]}
    return set().union(*(atom_ids(part) for part in name[1:]))


def mixed_name(name):
    atoms = atom_ids(name)
    return bool(atoms & {100, 101}) and bool(atoms - {100, 101})


def inserted_contacts(tracks, orbit):
    """Enumerate all retained-edge input placements and all unmarked output placements."""
    report, raw = {}, []
    for prep, t in (("10", 1), ("11", 1), ("01", 19), ("00", 22)):
        host, host_after = tracks[prep][t-1:t+1]
        words = trigger.reporter_neighbour(host)
        assert words == ((8, 4) if prep == "00" else (9, 4))
        owner, = (i for i, (_, w) in enumerate(host) if w & 8)
        # A full named match is necessary even allowing a different output cut for each ket.
        allowed = []
        for s in orbit:
            allowed.append({add.canonical(insert(host_after, s, cut, start))
                            for cut in range(len(host_after)) for start in (0, 1)})
        matches = {"free": 0, "target": 0, "mixed_names": 0}
        successful_placements = []
        witness = None
        trials = 0
        for cut in range(len(host)):
            if cut == owner:
                continue
            for start in (0, 1):
                quartet = []
                for j, cell in enumerate(orbit):
                    joined = insert(host, cell, cut, start)
                    after = add.forward(joined, EPS)
                    key = add.canonical(after)
                    mixed = [u for u, _ in after if mixed_name(u)]
                    free = key in allowed[(j+1) % 4]
                    wanted = key in allowed[(j+1+int(words == (9,4))) % 4]
                    matches["free"] += free
                    matches["target"] += wanted
                    matches["mixed_names"] += bool(mixed)
                    quartet.append(wanted)
                    raw.append([prep, t, cut, start, j, int(free), int(wanted), len(mixed)])
                    if witness is None and mixed:
                        witness = dict(input_cut=cut, register_start=start, ket=j,
                                       mixed_name=trigger.echo.name_text(mixed[0]))
                    trials += 1
                if all(quartet):
                    successful_placements.append([cut, start])
        report[prep] = dict(step=t, host_length=len(host), words=list(words), trials=trials,
                            matches=matches, successful_placements=successful_placements,
                            mixed_name_example=witness)
    return report, raw
