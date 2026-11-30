"""Exact retrospective audit of two rings and published H6 aggregates (no field inputs)."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, groupby, permutations, product
import json
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITES = (0, 1, 2, 3)


def checked_json(name, digest):
    data = (ROOT / name).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected input digest: {name}")
    return json.loads(data)


def table(word, offsets):
    return Counter(tuple(word[(i + t) % len(word)] for t in offsets) for i in range(len(word)))


def runs(word):
    start = next((i for i, x in enumerate(word) if x != word[i - 1]), 0)
    return [len(list(g)) for _, g in groupby(word[start:] + word[:start])]


def alternating_cumulant(counts):
    """Invert moment recursion on subsets containing the first site of each subset."""
    total = sum(counts.values())
    def cumulant_for(pattern):
        @cache
        def moment(sites):
            return F(sum(weight for x, weight in counts.items()
                         if all(x[i] == pattern[i] for i in sites)), total)

        @cache
        def cumulant(sites):
            value = moment(sites)
            for size in range(len(sites) - 1):
                for tail in combinations(sites[1:], size):
                    part = (sites[0],) + tail
                    other = tuple(i for i in sites if i not in part)
                    value -= cumulant(part) * moment(other)
            return value
        return cumulant(SITES)
    return sum(cumulant_for((a, b, a, b)) for a, b in permutations("012", 2))


def ring_audit(a, b):
    n = len(a)
    assert len(b) == n == 24
    for j, k in product(range(n), repeat=2):
        assert table(a, (0, j, k)) == table(b, (0, j, k))
    spin = {"1": 1, "2": -1}
    def autocorrelation(w):
        return [F(sum(spin[x] * spin[w[(i+r) % n]] for i, x in enumerate(w)), n) for r in range(n)]
    ac = autocorrelation(a)
    assert ac == autocorrelation(b)
    cells = {}
    words = (a, b)
    tables = [table(w, SITES) for w in words]
    for x in product("12", repeat=4):
        counts = [t[x] for t in tables]
        assert counts[0] - counts[1] == prod(spin[v] for v in x)
        cells["".join(x)] = counts
    records = {}
    for name, w, counts in zip(("A", "B"), words, tables):
        lengths = runs(w)
        assert sum(lengths) == n
        h6 = sum(max(0, d-5) for d in lengths)
        assert h6 == sum(v for x, v in table(w, range(6)).items() if len(set(x)) == 1)
        n_alt = sum(x == y == 1 for x, y in zip(lengths, lengths[1:] + lengths[:1]))
        assert n_alt == counts[tuple("1212")] + counts[tuple("2121")]
        pooled = Counter()
        for perm in permutations("012"):
            colour = dict(zip("012", perm))
            for x, v in counts.items():
                y = tuple(colour[i] for i in x)
                pooled[y] += v
                pooled[y[::-1]] += v
        stripe = counts.copy()
        stripe.update({(x,) * 4: 2 * v for x, v in Counter(w).items()})
        plaquettes = {}
        for nt, ns in [(4, 24), (8, 48)]:
            no_flux = 1 - F(3, 2) * F(len(lengths), 6 * nt * ns)
            plaquettes[f"{nt}x{ns}^3"] = [no_flux, no_flux - F(1, 4)]
        records[name] = dict(cyclic_runs=lengths, H6_windows=h6, alternating_windows=n_alt,
                             spin_4=F(sum(v*prod(spin[i] for i in x) for x,v in counts.items()), n),
                             K4=alternating_cumulant(counts), K4_sym=alternating_cumulant(pooled),
                             K4_stripe=alternating_cumulant(stripe), plaquettes=plaquettes)
    assert [records[k]["K4"] for k in ("A","B")] == [F(1,48), -F(1,16)]
    assert [records[k]["K4_sym"] for k in ("A","B")] == [-F(1,432), -F(37,432)]
    assert [records[k]["K4_stripe"] for k in ("A","B")] == [-F(47,432), -F(59,432)]
    markov = {}
    for p in (F(1,3), F(2,3)):
        counts = {x: F(1,3)*prod(p if i == j else (1-p)/2 for i,j in zip(x,x[1:]))
                  for x in product("012", repeat=4)}
        markov[str(p)] = dict(H6=p**5, K4=alternating_cumulant(counts))
    assert [v["K4"] for v in markov.values()] == [0,-F(1,216)]
    return dict(C=ac, verified_three_site_offset_pairs=n*n, tetragrams_A_B=cells, words=records, markov=markov)


def composition(summary):
    """Split the high/low contrast by the law of total covariance, at published window weights."""
    rows = summary["by_seed"]
    pooled = summary["pooled"]["counts"]
    assert pooled == [[sum(r["counts"][g][j] for r in rows.values()) for j in (0, 1)] for g in (0, 1)]
    (a, low), (b, high) = pooled
    total = low + high
    mean_x, mean_y = F(high, total), F(a+b, total)
    sxx = F(low * high, total)
    delta = F(b, high) - F(a, low)
    within = between = weight = F(0)
    support = {}
    for seed, row in rows.items():
        (a, l), (b, h) = row["counts"]
        n = l + h
        between += n * (F(h,n)-mean_x) * (F(a+b,n)-mean_y)
        if l and h:
            w = F(l*h, n)
            d = F(b,h) - F(a,l)
            support[seed] = d
            within += w*d
            weight += w
    assert (within + between)/sxx == delta
    return dict(pooled=delta, within_chain_differences=support,
                mean_common_chains_equal_weight=sum(support.values())/len(support),
                common_slope_chain_fixed_intercepts=within/weight,
                covariance_within_part=within/sxx, covariance_between_part=between/sxx,
                within_fraction=within/(sxx*delta), between_fraction=between/(sxx*delta))


def run_audit():
    reg = checked_json("SU3-165-registration.json", "ceb989fb0255e1b4a3cc428ee635cd52f1767d0fabc6e8a7e343e18b3245e56d")
    h = checked_json("orientation_summary.json", "cea571f5b3994576f6f4ecbb1c20f70abc6f2541c665a102af03166ede1f7b27")
    return dict(rings=ring_audit(reg["words"]["A"], reg["words"]["B"]),
                  H6={mask:composition(data) for mask,data in h["cuts"].items()},
                  field_D4_measured=False, confirmation_opened=False)


if __name__ == "__main__":
    print(json.dumps(run_audit(), indent=2, default=str))
