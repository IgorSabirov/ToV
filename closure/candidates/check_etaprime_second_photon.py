"""Exact planar kinematics and one allowed three-photon tensor. No event data."""
from fractions import Fraction as Q
from itertools import permutations
from math import ceil, log, log1p


def dot(a, b):
    """Minkowski product with signature +---."""
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def determinant_factor(photon):
    """det(p+, p-, k, e) up to the common pion factor in the pair rest frame."""
    k, e = photon
    return e[3] * k[1] - e[1] * k[3]


def field_product(first, second):
    k, e = first
    l, f = second
    return 2 * (dot(k, l) * dot(e, f) - dot(k, f) * dot(l, e))


def connected(photons):
    return sum(determinant_factor(photons[i])
               * field_product(photons[(i + 1) % 3], photons[(i + 2) % 3])
               for i in range(3))


def check_configuration(s, nx, ny):
    """One seam: s = second input direction; (nx,ny,0) = output direction."""
    assert nx * nx + ny * ny == 1
    total = (5, 1 + s, 0, 0)
    w = Q(dot(total, total) - 15, 2 * (5 - (1 + s) * nx))
    k_out = (w, w * nx, w * ny, 0)
    recoil = tuple(p - k for p, k in zip(total, k_out))
    assert w > 0 and dot(k_out, k_out) == 0 and dot(recoil, recoil) == 15
    normal = (0, 0, 0, 1)
    in_plane = (0, -ny, nx, 0) if ny else (0, 0, 1, 0)
    incoming = (((1, 1, 0, 0), normal), ((1, s, 0, 0), (0, 0, 1, 0)))
    values = []
    for e in (in_plane, normal):
        photons = (*incoming, (k_out, e))
        value = connected(photons)
        for k, pol in photons:
            assert dot(k, pol) == 0 and dot(pol, pol) == -1
        assert all(connected(order) == value for order in permutations(photons))
        for i, (k, _) in enumerate(photons):
            ward = list(photons)
            ward[i] = (k, k)
            assert connected(ward) == 0
        values.append(value)
    assert values[1] == 0
    return w, recoil, values[0]


def main():
    for mask, s in ((5, 1), (3, -1)):
        for nx, ny in ((s, 0), (-s, 0), (Q(3, 5), Q(4, 5))):
            w, recoil, amplitude = check_configuration(s, nx, ny)
            print(f"mask={mask} n=({nx},{ny},0) w={w} "
                  f"recoil=(E={recoil[0]},px={recoil[1]}) C_parallel={amplitude} C_z=0")
            if nx == s:
                assert (w, recoil, amplitude) == (1, (4, 1, 0, 0), 0)
            if nx == -s:
                assert w == (Q(3, 7) if mask == 5 else 1)
                assert amplitude == -4 * w
    p_limit = 0.001
    n = ceil(log(0.05) / log1p(-p_limit))
    assert (1 - p_limit) ** n <= 0.05 < (1 - p_limit) ** (n - 1)
    print(f"Independent ideal double-tag trials for a 95% upper limit: {n}")


if __name__ == "__main__":
    main()
