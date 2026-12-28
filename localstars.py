"""Finite exact checks for the local tournament laws. Python 3.10+."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod


def check_grouping():
    """Test the finite differences in (4) on all nonempty clutters on four points."""
    n = 4
    subsets = range(1, 1 << n)
    counts = [0, 0, 0]
    for mask in range(1, 1 << len(subsets)):
        family = [U for U in subsets if mask >> (U - 1) & 1]
        if any(U & V in (U, V) for U, V in combinations(family, 2)):
            continue
        counts[0] += 1
        for B in subsets:
            rows = [i for i in range(n) if B >> i & 1]
            coefficients = defaultdict(int)
            for k in range(1, len(family) + 1):
                for sub in combinations(family, k):
                    vec = tuple(max((n - U.bit_count() for U in sub if U >> i & 1),
                                    default=-1) for i in rows)
                    if min(vec) >= 0:
                        coefficients[vec] += (-1)**(k + 1)
            for vec, c in coefficients.items():
                delta = 0
                for cut in product((0, 1), repeat=len(rows)):
                    if any(all(not (U >> i & 1) or n - U.bit_count() <= v - h
                               for i, v, h in zip(rows, vec, cut))
                           for U in family):
                        delta += (-1)**sum(cut)
                assert delta == c
                assert abs(c) <= 2**len(rows)
                counts[1] += 1
                counts[2] = max(counts[2], abs(c))
    return counts


def check_interpolation():
    count = 0
    for R in range(11):
        for t in range(R + R % 2, 31, 2):
            pts = [Fraction(i, (R + 1) * 2**(12+t//2)) for i in range(1, R+2)]
            weights = [prod(((1-q)/(p-q) for q in pts if q != p), start=Fraction(1))
                       for p in pts]
            for k in range(R+1):
                assert sum(w*p**k for w, p in zip(weights, pts)) == 1
                count += 1
    return count


def check_correction():
    """Two stars on five players. Only the two-player bound is imposed.

    Here R=1. Use p=1/8,1/4 to test the algebra. No small-error or
    positivity assertion is intended at these toy parameters.
    """
    bits = tuple(product((0, 1), repeat=3))
    def kernel(x, y):
        return sum(w*prod((1+(1 if a == b else -1)*p)/2 for a, b in zip(x, y))
                   for p, w in [(Fraction(1, 8), -6), (Fraction(1, 4), 7)])
    k = {(x, y): kernel(x, y) for x in bits for y in bits}
    diff = {(x, y): int(x == y)-k[x, y] for x in bits for y in bits}
    count = 0
    changes = 0
    for shared in (0, 1):
        # x and y record which of the three other players beat each target.
        def h(x, y):
            return 1 + Fraction((-1)**(shared+sum(x)+sum(y)), 5)
        bad = [(x, y) for x in bits for y in bits if not any(a*b for a, b in zip(x, y))]
        def corrected(x, y):
            return h(x, y) - sum(diff[x, u]*diff[y, v]*h(u, v) for u, v in bad)
        z = {(x, y): corrected(x, y) for x in bits for y in bits}
        changes += sum(z[x, y] != h(x, y) for x in bits for y in bits)
        for fixed in bits:
            for i, b in product(range(3), range(2)):
                pool = [x for x in bits if x[i] == b]
                assert sum(z[x, fixed] for x in pool) == len(pool)
                assert sum(z[fixed, x] for x in pool) == len(pool)
                count += 2
    assert changes > 0
    return count, changes


def check_rows():
    """Check the row/column boundary used in the proof of (4) in localrows.md."""
    count = 0
    for t, N in ((2, 3), (3, 3), (4, 2)):
        rows = [sum(1 << (i*N+j) for j in range(N)) for i in range(t)]
        cols = [sum(1 << (i*N+j) for i in range(t)) for j in range(N)]
        for d in range(1, min(N, t)):
            for x in range(1 << (N*t)):
                for col in cols:
                    if (x & col).bit_count() > d:
                        continue
                    for y in range(1 << t):
                        if y.bit_count() > d:
                            continue
                        z = x & ~col
                        for i, row in enumerate(rows):
                            if y >> i & 1:
                                z |= row & col
                        for row in rows:
                            if (x & row).bit_count() > d >= (z & row).bit_count():
                                assert (x & row).bit_count() == d+1 and x & row & col
                                count += 1
    return count


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    families, coeffs, maximum = check_grouping()
    print(f'Nonempty clutters: {families}. Grouped coefficients: {coeffs}. Maximum absolute value: {maximum}.')
    print(f'Interpolation identities: {check_interpolation()}.')
    marginals, changed = check_correction()
    print(f'Corrected two-star marginals: {marginals}. Changed entries: {changed}.')
    print(f'Fourier boundary checks: {check_rows()}.')
