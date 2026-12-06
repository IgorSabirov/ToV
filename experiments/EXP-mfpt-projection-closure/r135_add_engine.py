"""Pinned R135 ADD neighbour engine functions used for the independent length rerun.

Source: IgorSabirov/vm-lab
Commit: 008436d070a4fa31e43dc7e67975af12e8ad91b8
Path: analysis/ADD_NEIGHBOR_SYNTHESIS_20261117/verify.py
Upstream Git blob SHA-1: f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951
Upstream file SHA-256 (pinned in R135 CHECKS.json): d46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1

The transition primitives below are transcribed without changing their rules.
Only the small run_lengths wrapper is ToV-side glue.
"""


def left(u):
    return u[1] if u[0] == 'v' else ('l', u)


def right(u):
    return u[2] if u[0] == 'v' else ('r', u)


def join(x, y):
    if x[0] == 'l' and y[0] == 'r' and x[1] == y[1]:
        return x[1]
    return ('v', x, y)


def named(w):
    return tuple((('atom', i), s) for i, s in enumerate(w))


def transport(x, channels=1, inverse=False):
    a_mask = sum(1 << (2*c) for c in range(channels))
    b_mask = 2*a_mask
    return tuple((join(right(u), left(x[(i+1) % len(x)][0])),
                  ((s & a_mask) | (x[(i+1) % len(x)][1] & b_mask))
                  if inverse else
                  ((s & b_mask) | (x[(i+1) % len(x)][1] & a_mask)))
                 for i, (u, s) in enumerate(x))


def interact(x, eps=(1,)):
    split = {3 << (2*c): ((1 << (2*c), 2 << (2*c)) if e == 1
                         else (2 << (2*c), 1 << (2*c)))
             for c, e in enumerate(eps)}
    merge = {v: k for k, v in split.items()}
    n = len(x)
    starts = {i for i in range(n) if n > 1 and
              (x[i][1], x[(i+1) % n][1]) in merge}
    ends = {(i+1) % n for i in starts}
    start = next(i for i in range(n) if i not in ends)
    out, k = [], 0
    while k < n:
        i = (start+k) % n
        u, s = x[i]
        if i in starts:
            v, t = x[(i+1) % n]
            out.append((join(u, v), merge[s, t]))
            k += 2
        elif s in split:
            a, b = split[s]
            out.extend(((left(u), a), (right(u), b)))
            k += 1
        else:
            out.append((u, s))
            k += 1
    return tuple(out)


def forward(x, eps=(1,)):
    return transport(interact(x, eps), len(eps))


def run_lengths(word, eps, steps):
    """Return initial and successive ADD ring lengths for a labelled word."""
    state = named(tuple(int(x) for x in word))
    lengths = [len(state)]
    for _ in range(steps):
        state = forward(state, eps)
        lengths.append(len(state))
    return lengths
