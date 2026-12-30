"""Finite exact checks for packing disjoint sets of predecessors. Python 3.10+."""

from itertools import combinations, combinations_with_replacement
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def paley(order):
    squares = {(i * i) % order for i in range(1, order)}
    out = [sum(1 << ((i + x) % order) for x in squares) for i in range(order)]
    for i, j in combinations(range(order), 2):
        assert ((out[i] >> j) ^ (out[j] >> i)) & 1
    return out


def subsets(size, k):
    for positions in combinations(range(size), k):
        yield sum(1 << x for x in positions)


def deterministic(order, n):
    """Check all allowed U and three values of a in (2) by clearing powers."""
    out = paley(order)
    whole = (1 << order) - 1
    pred = [whole ^ mask ^ (1 << i) for i, mask in enumerate(out)]
    assert all(any(P & hits == P for hits in out) for P in subsets(order, n))
    checks = 0
    for t in range(1, n + 1):
        for num, den in ((5, 4), (3, 2), (2, 1)):
            scale = den * n * (1 << (t - 1))
            for k in range(min(order, (num - den) * n * (1 << (t - 1)) // num) + 1):
                for U in subsets(order, k):
                    def cost(S):
                        return S.bit_count() * scale + (S & U).bit_count() * num * order
                    R = whole
                    P = 0
                    for _ in range(t - 1):
                        z = min((i for i in range(order) if (R >> i) & 1),
                                key=lambda i: cost(R & pred[i]))
                        assert 2 * cost(R & pred[z]) <= cost(R)
                        R &= pred[z]
                        P |= 1 << z
                    m, f = R.bit_count(), (R & U).bit_count()
                    assert cost(R) <= num * n * order and f < n
                    z = max((i for i in range(order) if not (R & U & ~out[i])),
                            key=lambda i: (R & out[i]).bit_count())
                    assert order * (R & out[z]).bit_count() ** (n - f) >= m ** (n - f)
                    P |= 1 << z
                    assert P.bit_count() == t
                    H = R & pred[z]
                    assert H and not H & U and H == sum(
                        1 << i for i in range(order) if out[i] & P == P)
                    value = 2 * num * order - den * (1 << t) * H.bit_count()
                    assert value > 0 and order * value ** n >= (2 * num * order) ** n
                    checks += 1
    return checks


def increasing():
    """All multisets of four upsets on a cube with unequal bit probabilities."""
    cube = range(8)
    upsets = [a for a in range(256) if all(
        not ((a >> x) & 1) or ((a >> (x | y)) & 1) for x in cube for y in cube)]
    assert len(upsets) == 20
    weights = [prod((2 + i) if (x >> i) & 1 else (1 + 2 * i)
                    for i in range(3)) for x in cube]
    checks = equal = 0
    for events in combinations_with_replacement(upsets, 4):
        single = [0] * len(events)
        any_win = many = 0
        for x, w in enumerate(weights):
            labels = [i for i, a in enumerate(events) if (a >> x) & 1]
            if labels:
                any_win += w
                if len(labels) >= 2:
                    many += w
                else:
                    single[labels[0]] += w
        gap = (2 * sum(weights) * many - any_win ** 2
               + sum(z ** 2 for z in single) - many ** 2)
        assert gap >= 0
        equal += gap == 0
        checks += 1
    return checks, equal


def ordered_families(universe, t, r):
    if not r:
        yield ()
        return
    for first in combinations(sorted(universe), t):
        for tail in ordered_families(universe.difference(first), t, r - 1):
            yield (frozenset(first),) + tail


def overlap(P, Q):
    return [[len(x & y) for y in Q] for x in P]


def covariance(t, r, size):
    """Enumerate all families against a fixed one and all fresh row outcomes."""
    universe = set(range(size))
    P = next(ordered_families(universe, t, r))
    outcomes = 1 << size
    masks = {}
    for test in subsets(size, t):
        # Bit x is set if player with win pattern x beats the full test.
        mask = 1 << test
        for i in universe:
            if not ((test >> i) & 1):
                mask |= mask << (1 << i)
        masks[test] = mask

    def event(family):
        one = two = 0
        for test in family:
            m = masks[sum(1 << v for v in test)]
            two |= one & m
            one |= m
        return two

    B = event(P)
    count = B.bit_count()
    checks = equal = 0
    pairs = list(combinations(range(r), 2))
    for Q in ordered_families(universe, t, r):
        w = overlap(P, Q)
        S = sum((1 << (w[i][h] + w[i][k] + w[j][h] + w[j][k])) - 1
                for i, j in pairs for h, k in pairs)
        C = event(Q)
        assert C.bit_count() == count
        cov = (B & C).bit_count() * outcomes - count ** 2
        assert 0 <= (cov << (4 * t)) <= S * outcomes ** 2
        equal += (cov << (4 * t)) == S * outcomes ** 2
        checks += 1
    return checks, equal


def four_types():
    """Verify the four combinatorial bounds before taking asymptotic limits."""
    rng = Random(902)
    totals = [0] * 4
    for _ in range(5000):
        d = rng.randrange(2, 7)
        t = rng.randrange(4 * d, 8 * d)
        r = rng.randrange(2, 10)
        keep = rng.randrange(r + 1)
        size = rng.randrange(r * t, 3 * r * t)
        P = [frozenset(range(i * t, (i + 1) * t)) for i in range(r)]
        perm = list(range(keep * t)) + rng.sample(range(keep * t, size), (r - keep) * t)
        for _ in range(rng.randrange(3 * d)):
            i, j = rng.sample(range(r * t), 2)
            perm[i], perm[j] = perm[j], perm[i]
        Q = [frozenset(perm[i * t:(i + 1) * t]) for i in range(r)]
        w = overlap(P, Q)
        u = sum(map(sum, w))
        big = [x for row in w for x in row if x >= d]
        H, v = len(big), sum(big)
        sums = [0] * 4
        pairs = list(combinations(range(r), 2))
        for i, j in pairs:
            for h, k in pairs:
                a, b, c, e = w[i][h], w[i][k], w[j][h], w[j][k]
                s = a + b + c + e
                if max(a, b, c, e) < d:
                    part = 0
                elif max(min(a, e), min(b, c)) < d:
                    part = 1
                elif s <= 2 * t - d:
                    part = 2
                else:
                    part = 3
                sums[part] += (1 << s) - 1
                totals[part] += s > 0
        assert sums[0] <= (u * r * r) << (4 * d)
        assert sums[1] <= (H * r * r) << (t + 2 * d)
        assert sums[2] <= (H * H) << (2 * t - d)
        assert sums[3] * 2 * (t - 3 * d) <= ((r - 1) * v) << (2 * t)
    assert min(totals) > 0
    return totals


if __name__ == "__main__":
    for m, n in ((3, 1), (7, 2), (19, 3)):
        print(f"Paley {m}, S_{n}, weighted constructions:", deterministic(m, n))
    print("Increasing events, checks and equalities:", increasing())
    for t, r, size in ((2, 2, 5), (2, 3, 7), (2, 4, 9), (3, 3, 10), (4, 3, 12)):
        print(f"Covariance, t={t}, r={r}, pool={size}, checks and equalities:",
              covariance(t, r, size))
    print("Nonzero contributions in four overlap types:", *four_types())
