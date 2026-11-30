"""Read the pair on L two-level sites using the previously frozen bond Hamiltonian."""
from math import sqrt
from native import readout
from device import gate


def evolve(length, sites, sweeps, phases, law):
    _, p, q = phases
    wave = [0j]*(1<<length)
    for mask, z in sites.items():
        wave[mask] = z
    for _ in range(sweeps):
        for j in range(length-1):
            coupling = 0 if law=="uniform_0" or j==1 else 2
            matrix = gate(coupling)
            a, b = 1<<j, 2<<j
            for root in range(len(wave)):
                if root & (a|b):
                    continue
                left, right, pair = root|a, root|b, root|a|b
                x,y = wave[left],wave[right]
                wave[root] *= matrix[0][0]
                wave[left] = matrix[1][1]*x + matrix[1][2]*y
                wave[right] = matrix[2][1]*x + matrix[2][2]*y
                wave[pair] *= matrix[3][3]
        for mask in range(len(wave)):
            at_zero = mask & 1
            wave[mask] *= p**at_zero * q**(mask.bit_count()-at_zero)
    return dict(enumerate(wave))


def controls_and_pair(length, offset, steps, exchange, phases, law):
    second = 1<<offset
    seeds = {"vac":{0:1}, "pair":{1|second:1}}
    if exchange:
        z = sqrt(0.5)
        seeds.update(X={1:z,second:z}, Y={1:z,second:1j*z})
    else:
        seeds.update(first={1:1},second={second:1})
    return {label:readout(ket,evolve(length,ket,steps//2,phases,law),phases[0])
            for label,ket in seeds.items()}
