"""Exact checks for the tensor and Fourier formulas in dense.md."""
from collections import defaultdict
from itertools import product
from math import prod
from random import Random


def sign_counts(m, r, weights):
    """Sum the row factors using only counts of plus signs."""
    words = [tuple((a >> i) & 1 for i in range(m)) for a in range(1 << m)]
    counts = {(0,) * m: 1}
    for _ in range(r):
        out = defaultdict(int)
        for k, mass in counts.items():
            for word, w in zip(words, weights):
                out[tuple(a + b for a, b in zip(k, word))] += w * mass
        counts = out
    factors = [(1 << r) - 2 * r + 2 * i for i in range(r)] + [0]
    return sum(mass * prod(factors[i] for i in k) for k, mass in counts.items())


def walsh(weights):
    """Integer numerators of the monomial expectations."""
    return [
        sum(w * (-1) ** (a & ~b).bit_count() for b, w in enumerate(weights))
        for a in range(len(weights))
    ]


def admissible(m, arrays, h, denominator):
    """The sum at left in (2), multiplied by denominator**m."""
    full = (1 << m) - 1
    counts = {(0, 0): 1}
    for array in arrays:
        out = defaultdict(int)
        for (used, once), mass in counts.items():
            for mask, w in enumerate(array):
                new_once = ((once & ~mask) | (mask & ~used)) & full
                out[used | mask, new_once] += mass * w
        counts = out
    return sum(
        mass * h ** used.bit_count() * denominator ** (m - used.bit_count())
        for (used, once), mass in counts.items() if not once
    )


def main():
    rng = Random(902)
    cases = 0
    for m, r in [(2, 4), (2, 12), (2, 40), (2, 64),
                 (3, 5), (3, 8), (3, 12), (4, 4), (4, 6)]:
        for _ in range(3):
            weights = [rng.randrange(1, 25) for _ in range(1 << m)]
            den = (1 << r) - r - 1
            lhs = sign_counts(m, r, weights)
            rhs = admissible(m, [walsh(weights)] * r, -1, den)
            assert lhs == rhs
            cases += 1
    print(f"Fourier identities checked by two exact recurrences: {cases}")
    cases = 0
    for m, r in product(range(1, 5), (40, 44, 64, 80)):
        den = (1 << r) - r - 1
        h = 1 << (r // 4)
        assert h * (1 << (r // 2 - 1)) * r * (r - 1) <= den
        for _ in range(4):
            arrays = [[rng.randrange(50) for _ in range(1 << m)] for _ in range(r)]
            lhs = admissible(m, arrays, h, den)
            rhs2 = den ** (2 * m) * prod(sum(x*x for x in arr) for arr in arrays)
            assert lhs**2 <= rhs2
            cases += 1
    print(f"Weighted tensor inequalities checked on integer arrays: {cases}")


if __name__ == "__main__":
    main()
