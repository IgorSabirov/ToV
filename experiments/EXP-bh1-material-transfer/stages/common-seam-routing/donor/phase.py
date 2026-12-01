"""Named echo on one qubit and the full R130 ket. No expected bits or phases are inputs."""
import cmath
import sys
from pathlib import Path

EXPS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPS / "EXP-r130-crosscheck"))
import r130_reference as add

EPS = (1, -1)


def seed(x, y):
    return add.named((8+x, 4, 0, y, 0, 0))


def reporter(state):
    sites_a = [u for u,w in state if w & 4]
    sites_b = [u for u,w in state if w & 8]
    if len(sites_a) != 1 or len(sites_b) != 1:
        raise ValueError("Expected one a2 and one b2")
    return sites_a[0], sites_b[0]


def trace(initial, steps):
    states = [initial]
    for _ in range(steps):
        states.append(add.forward(states[-1], EPS))
    return states


def backtrack(states, count):
    state = states[-1]
    for t in range(1, count+1):
        state = add.backward(state, EPS)
        if not add.equal(state, states[-1-t]):
            raise ValueError("Backward step lost named geometry or occupation")
    return state


def reverse_by_forward(states):
    def turn(state):
        return add.interact(add.r2(state), EPS)
    reverse = trace(turn(states[-1]), len(states)-1)
    return all(add.equal(turn(r), s) for r,s in zip(reverse,reversed(states)))


def phases_at_sites(final_ring, theta):
    amplitude = 1+0j
    for _, word in final_ring:
        a = (word >> 2) & 1
        b = (word >> 3) & 1
        amplitude *= cmath.exp(1j*theta*a*b)
    return amplitude


def interfere(held, evolved, factor):
    # Recombine the arms with a final balanced beam splitter in each basis.
    ref_key = add.canonical(held)
    out_key = add.canonical(evolved)
    probabilities = []
    for phase in (1, -1j):
        output = {ref_key: 0.5+0j}
        output[out_key] = output.get(out_key, 0j) + phase*factor/2
        probabilities.append(sum(abs(z)**2 for z in output.values()))
    return probabilities


def plates(initial, phases):
    g, p, q = phases
    local = dict(initial)
    if local[("atom",0)] & 1:
        g *= p
    if local[("atom",3)] & 1:
        g *= q
    return g


def name_text(u):
    if u[0]=="atom":
        return str(u[1])
    if u[0]=="v":
        return f"({name_text(u[1])}∨{name_text(u[2])})"
    return name_text(u[1])+"."+u[0]


def ports(state):
    a,b = reporter(state)
    return dict(vertices=len(state), a2=name_text(a), b2=name_text(b),
                bit=int(a==b), b2_word=dict(state)[b])
