"""Three Q06 port operations used by the BH1 comparison."""
MAT, OUT, BACK = 1, 8, 4


def direction_swap(ring):
    return tuple((u,(w & 3) | ((w & OUT)>>1) | ((w & BACK)<<1)) for u,w in ring)


def flip_from_neighbour(ring):
    return tuple((u,w ^ (OUT if ring[i-1][1]&MAT else 0)) for i,(u,w) in enumerate(ring))


def cross_swap(ring):
    # Disjoint wire pairs M_j <-> A_(j-1). Graph is fixed during the gates.
    n = len(ring)
    return tuple((u, (w & ~(MAT|BACK)) | (BACK if ring[i-1][1]&MAT else 0)
                    | (MAT if ring[(i+1)%n][1]&BACK else 0))
                 for i,(u,w) in enumerate(ring))
