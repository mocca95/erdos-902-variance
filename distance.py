"""Finite checks for the distance and packing notes. Python 3, standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def weight(row):
    """Row factor multiplied by 2**r - r - 1."""
    r = len(row)
    return 0 if all(row) else 2**r - 2*r + 2*sum(row)


def moments():
    checks = 0
    for r in range(3, 10):
        d = 2**r - 1 - r
        for h in range(r+1):
            # Two independent completions after the same first h signs.
            total = 0
            for shared in product(range(2), repeat=h):
                left = sum(weight(shared + suffix)
                           for suffix in product(range(2), repeat=r-h))
                if h <= 1:
                    assert left == d * 2**(r-h)
                total += left * left
            assert Q(total, 2**(2*r-h)) == d*d + 2**h - 1 - h
            checks += 1
    print("single-row overlap identities", checks)


def integration():
    rng = Random(902)
    tested = 0
    for r in (3, 4, 5):
        d, m, n = 2**r - r - 1, 4, 7
        for _ in range(4):
            rows = [[rng.randrange(2) for _ in range(n)] for _ in range(m)]
            masses = [rng.randint(1, 9) for _ in range(n)]
            den = sum(masses)
            # Direct integral by a tensor enumeration.
            def total(distinct):
                out = 0
                for indices in product(range(n), repeat=r):
                    if distinct and len(set(indices)) != r:
                        continue
                    term = 1
                    for j in indices:
                        term *= masses[j]
                    for row in rows:
                        term *= weight([row[j] for j in indices])
                    out += term
                return Q(out, (den**r)*(d**m))

            # A different calculation by inclusion and exclusion over rows.
            # Expand each factor as d + 1 + sum signs - 2**r I(all wins).
            # Accumulate powers of each single-column pattern.
            cols = Counter()
            for j, mass in enumerate(masses):
                cols[tuple(row[j] for row in rows)] += mass
            terms = 0
            for choices in product(range(-2, r), repeat=m):
                c = 1
                for k in choices:
                    if k == -2:
                        c *= d+1
                    elif k == -1:
                        c *= -(2**r)
                for pos in range(r):
                    inner = 0
                    for pattern, mass in cols.items():
                        value = mass
                        for bit, k in zip(pattern, choices):
                            if k == -1:
                                value *= bit
                            elif k == pos:
                                value *= 2*bit-1
                        inner += value
                    c *= inner
                terms += c
            assert total(False) == Q(terms, (den**r)*(d**m))
            # For distinct columns only, support is exactly the uncovered sets.
            mass = total(True)
            possible = any(all(not all(row[j] for j in J) for row in rows)
                           for J in combinations(range(n), r))
            assert (mass > 0) == possible
            tested += 1
    print("weighted tensor integrals and support", tested)


def all_seven():
    # S_2 forces indegree at least three since each predecessor set has S_1.
    # Since the sum is 21 the indegrees all equal three.
    edges = list(combinations(range(7), 2))
    size = 1 << len(edges)
    dist = bytearray([255])*size
    indegrees = [0]*7
    pred = [0]*7
    seen = 0

    def visit(k, code):
        nonlocal seen
        if k == len(edges):
            seen += 1
            if all(pred[i] & pred[j] for i, j in edges):
                dist[code] = 0
            return
        i, j = edges[k]
        for direction, (winner, loser) in enumerate(((i, j), (j, i))):
            if indegrees[loser] < 3:
                indegrees[loser] += 1
                pred[loser] |= 1 << winner
                visit(k+1, code | (direction << k))
                pred[loser] ^= 1 << winner
                indegrees[loser] -= 1

    visit(0, 0)
    print("regular labelled tournaments", seen)
    # Hypercube distance transform. Each sweep allows one more coordinate
    # to differ from a member of the zero set.
    for bit in range(len(edges)):
        stride = 1 << bit
        for start in range(0, size, stride*2):
            for i in range(start, start+stride):
                a, b = dist[i], dist[i+stride]
                if a+1 < b:
                    dist[i+stride] = a+1
                if b+1 < a:
                    dist[i] = b+1
    counts = sorted(Counter(dist).items())
    assert counts[0] == (0, 240) and counts[-1][0] <= 21
    print("distance to S_2 by game reversals (distance, count)", counts)
    print("all labelled tournaments", sum(v for _, v in counts))


if __name__ == "__main__":
    moments()
    integration()
    all_seven()
