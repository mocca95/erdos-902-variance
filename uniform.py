"""Exact checks for uniform.md. Standard library, Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def balls(r, max_n):
    return [sum(comb(r, j) for j in range(k+1)) for k in range(max_n+1)]


def potential():
    m = 5
    pairs = list(combinations(range(m), 2))
    ready = {(n, r): balls(r, n) for n in range(1, m+1) for r in range(n+1)}
    paths = steps = tight = 0
    for A in range(1 << len(pairs)):
        edges = [0]*m
        for bit, (i, j) in enumerate(pairs):
            a, b = (i, j) if (A >> bit) & 1 else (j, i)
            edges[a] |= 1 << b
        for n in range(1, m+1):
            for k in range(n+1):
                losses = {v: 0 for v in range(m)}
                start = m * ready[n, n][k]
                for r in range(n, 0, -1):
                    old = sum(ready[n, r][k-i] for i in losses.values() if i <= k)
                    w = {v: comb(r-1, k-i) if i <= k else 0 for v, i in losses.items()}
                    delta = {v: sum((-1 if edges[v] >> y & 1 else 1)*w[y]
                                    for y in losses if v != y) for v in losses}
                    assert sum(w[v]*delta[v] for v in losses) == 0
                    v = min(delta, key=delta.get)
                    assert delta[v] <= 0
                    del losses[v]
                    for y in losses:
                        losses[y] += (edges[v] >> y) & 1
                    new = sum(ready[n, r-1][k-i] for i in losses.values() if i <= k)
                    assert 2*new <= old
                    steps += 1
                end = sum(i <= k for i in losses.values())
                assert (end << n) <= start
                tight += (end << n) == start
                paths += 1
    print("five-player tournaments", 1 << len(pairs), "paths", paths,
          "steps", steps, "tight", tight)


def binary_spaces(n):
    spaces = {frozenset([0])}
    for v in range(1, 1 << n):
        spaces |= {C | frozenset(x ^ v for x in C) for C in spaces}
    return sorted(spaces, key=lambda C: (len(C), sorted(C)))


def histogram(C, v, n):
    counts = Counter((x ^ v).bit_count() for x in C)
    return [counts[w] for w in range(n+1)]


def check_codes():
    n = 5
    tests = 0
    spaces = binary_spaces(n)
    for C in spaces:
        center = histogram(C, 0, n)
        dual = [v for v in range(1 << n) if all((x & v).bit_count() % 2 == 0 for x in C)]
        for t in (0, 1, 2, 4):
            # Weight t/4. Use a common denominator of 4^n.
            vals = [t**j * 4**(n-j) for j in range(n+1)]
            mass = sum(a*b for a, b in zip(center, vals))
            dmass = sum(i*a*b for i, (a, b) in enumerate(zip(center, vals)))
            assert (4+t)*dmass <= n*t*mass
            for v in range(1 << n):
                f = sum(a*b for a, b in zip(histogram(C, v, n), vals))
                tr = sum((-1)**((u & v).bit_count()) * (4+t)**(n-u.bit_count())
                         * (4-t)**u.bit_count() for u in dual)
                assert f * (1 << n) == len(C)*tr
                assert f <= mass
                tests += 1
    print("spaces", len(spaces), "weight identities", tests)


def product_balls():
    # Keep one representative per weight histogram to reduce runtime.
    p = 3
    types = {(tuple(histogram(C, 0, p)), tuple(histogram(C, v, p)))
             for C in binary_spaces(p) for v in range(1 << p)}
    best = Fraction(1)
    count = larger = 0
    for pairs in product(sorted(types), repeat=3):
        n = len(pairs)*p
        freq = [[1], [1]]
        for pair in pairs:
            for a in range(2):
                new = [0]*(len(freq[a])+p)
                for i, x in enumerate(freq[a]):
                    for j, y in enumerate(pair[a]):
                        new[i+j] += x*y
                freq[a] = new
        c = d = 0
        for u, v in zip(*freq):
            c += u
            d += v
            assert d <= 2**(p+1)*(n+1)**8*c
            best = max(best, Fraction(d, c))
            larger += d > c
            count += 1
    assert larger
    print("product ball tests", count, "larger translates", larger, "max ratio", best)


def records():
    # V has dimension 3. Domains are the seven planes. Output dimension 4.
    planes = [frozenset(x for x in range(8) if not (x & a).bit_count() % 2)
              for a in range(1, 8)]
    def linear(cols, mask):
        v = 0
        for j, y in enumerate(cols):
            if (mask >> j) & 1:
                v ^= y
        return v

    checks = 0
    for cols in ((1, 2, 4), (3, 5, 6), (0, 1, 2)):
        M = [linear(cols, mask) for mask in range(8)]
        valid = [P for P in planes if len({M[u] for u in P}) == 4]
        base = valid[0]
        for w in range(16):
            rep, shift = min((w ^ M[u], u) for u in base)
            for P in valid:
                coset = {shift ^ u for u in P}
                for c in range(16):
                    direct = Counter((w ^ M[u] ^ c).bit_count() for u in P)
                    recorded = Counter((rep ^ M[u] ^ c).bit_count() for u in coset)
                    assert direct == recorded
                    checks += 1
    print("recorded loss histograms", checks)


if __name__ == "__main__":
    potential()
    check_codes()
    product_balls()
    records()
