"""F=QI on oriented cyclic words for eps=(+1,-1). Names are projected out."""
import argparse
import json

SPLIT = {3: (1, 2), 12: (8, 4)}
MERGE = {pair: label for label, pair in SPLIT.items()}


def cycle(word):
    return min(word[i:] + word[:i] for i in range(len(word)))


def step(word):
    # Choose a cut outside a merging pair, including a merge across the old cut.
    if len(word) > 1 and (word[-1], word[0]) in MERGE:
        word = word[-1:] + word[:-1]
    local = []
    i = 0
    while i < len(word):
        pair = word[i:i + 2]
        if pair in MERGE:
            local.append(MERGE[pair])
            i += 2
        else:
            local.extend(SPLIT.get(word[i], (word[i],)))
            i += 1
    return tuple((s & 10) | (local[(i + 1) % len(local)] & 5) for i, s in enumerate(local))


def charges(word):
    one = [sum((s >> bit) & 1 for s in word) for bit in range(4)]
    a = [(s & 1) + ((s >> 1) & 2) for s in word]
    b = [((s >> 1) & 1) + ((s >> 2) & 2) for s in word]
    values = one + [a.count(3), b.count(3)]
    for ports, pairs in [(a, [(2, 1), (2, 3), (3, 1), (3, 3)]),
                         (b, [(1, 2), (1, 3), (3, 2), (3, 3)])]:
        edges = list(zip(ports, ports[1:] + ports[:1]))
        values.extend(edges.count(pair) for pair in pairs)
    return values


def v(k):
    return (1,) + (0,) * k + (2, 0, 12, 0)


def calculate(limit):
    first, second = (3, 4, 8), (1, 12, 2)
    periodic = [first]
    for _ in range(3):
        periodic.append(cycle(step(periodic[-1])))
    expected = [cycle(w) for w in [(3,4,8), (0,6,0,9), (1,8,4,2), (3,4,8)]]
    # A word with a nonzero pair counter prevents a vacuous all-zero implementation.
    control = charges((1, 2, 12))
    checks = dict(period_three=periodic == expected, enters_family=cycle(step(step(second))) == cycle(v(1)),
                  same_sector=charges(first) == charges(second) == [1]*4 + [0]*10,
                  positive_pair_control=control[6] == control[10] == 1,
                  grows=all(cycle(step(v(k))) == cycle(v(k+1)) for k in range(1, limit+1)),
                  conserves=all(charges(v(k)) == charges(first) for k in range(1, limit+1)))
    return dict(assertions=checks, charges=charges(first), period=3 if checks['period_three'] else None,
                max_k=limit, periodic_words=periodic, control=control)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--profile', choices=['fast','deep'], required=True)
    profile = p.parse_args().profile
    info = calculate(8 if profile == 'fast' else 128)
    print(json.dumps(info, ensure_ascii=False, sort_keys=True))
    raise SystemExit(0 if all(info['assertions'].values()) else 1)
