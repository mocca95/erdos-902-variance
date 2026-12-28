"""Small exact checks for nonextension.md. No asymptotic claim relies on them."""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def cancellations():
    # Four observed stars, two marker players, ten outside players.
    # A bit is one when the outside player wins. Permuting these ten
    # players covers all marker partitions.
    m = 10
    all_bits = (1 << m) - 1
    markers = (31, all_bits ^ 31, 0, 0)
    count = 0
    for forced in markers:
        free = all_bits ^ forced
        values = [0 if x & forced else (-1)**((x & free).bit_count())
                  for x in range(1 << m)]
        assert values[0] == 1
        for t in range(5):
            for T in combinations(range(m), t):
                mask = sum(1 << j for j in T)
                assert free & ~mask
                sums = Counter()
                for x, v in enumerate(values):
                    sums[x & mask] += v
                assert len(sums) == (1 << t)
                assert all(v == 0 for v in sums.values())
                count += len(sums)
        assert sum(v for x, v in enumerate(values) if not x & free) == 1
    return count


def uniqueness():
    edges = list(combinations(range(5), 2))
    hits = 0
    for bits in range(1 << len(edges)):
        wins = {(a, b) if bits >> i & 1 else (b, a)
                for i, (a, b) in enumerate(edges)}
        for r in range(1, 5):
            count = sum(all((y, x) in wins for y in Y for x in range(5) if x not in Y)
                        for Y in combinations(range(5), r))
            assert count <= 1
            hits += count
    return hits


def parity():
    # Toy moment obstruction only. No tournament or conditional PSD
    # assertion is made for these small parameters.
    N, r = 16, 4
    lam = Fraction(1, 10)
    laws = {}
    for k in range(r+1):
        probs = {x: (1 - (lam if k == r else 0)*prod(x))*Fraction(1, 2**k)
                 for x in product((-1, 1), repeat=k)}
        assert min(probs.values()) >= 0 and sum(probs.values()) == 1
        if k:
            for x, p in laws[k-1].items():
                assert probs[x+(-1,)] + probs[x+(1,)] == p
        laws[k] = probs
    moments = {k: sum(prod(x)*p for x, p in law.items())
               for k, law in laws.items()}
    terms = Counter()
    for x in product(range(N), repeat=r):
        terms[sum(c % 2 for c in Counter(x).values())] += 1
    total = sum(v*moments[k] for k, v in terms.items()) / N**r
    assert total == (3*N*N-2*N-lam*N*(N-1)*(N-2)*(N-3)) / N**4 < 0
    return sorted(terms.items()), total


if __name__ == '__main__':
    print("Conditional column sums equal to zero", cancellations())
    print("Unique winning parts over all five-player tournaments and sizes", uniqueness())
    counts, result = parity()
    print("Terms by number of odd multiplicities", counts)
    print("Implied fourth moment in the toy model", result)
