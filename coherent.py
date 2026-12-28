"""Finite differences, an exact discrete analogue of the measure in coherent.md."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run without -O")

GRID = 160
CUT = (0, 15, 24, 31)


@lru_cache(None)
def kernel(orders):
    """Apply backward differences in each coordinate of a truncated product."""
    n = len(orders)
    data = {}
    for z in product(range(CUT[1] + 1), repeat=n):
        a = sorted(z, reverse=True)
        if all(sum(a[:h]) <= CUT[h] for h in range(1, n+1)):
            data[z] = prod(comb(x+k-1, k-1) for x, k in zip(z, orders))
    for i, k in enumerate(orders):
        for _ in range(k):
            new = defaultdict(int)
            for z, weight in data.items():
                new[z] += weight
                new[z[:i] + (z[i]+1,) + z[i+1:]] -= weight
            data = {z: w for z, w in new.items() if w}
    return data


def faces(orders):
    n = len(orders)
    data = kernel(orders)
    assert data[(0,)*n] == 1
    for i, k in enumerate(orders):
        for degree in range(k):
            projected = defaultdict(int)
            for z, w in data.items():
                projected[z[:i]+z[i+1:]] += w*z[i]**degree
            assert not any(projected.values())
    counts = 0
    for b in range(1, n+1):
        for B in combinations(range(n), b):
            face = {tuple(z[i] for i in B): w for z, w in data.items()
                    if tuple(i for i, x in enumerate(z) if x) == B}
            reduced = kernel(tuple(orders[i] for i in B))
            assert face == {z: w for z, w in reduced.items() if all(z)}
            assert sum(face.values()) == (-1)**b
            for z in face:
                assert sum(z)*4 <= GRID
                for h in range(b):
                    assert 16*(h+1)**2 * sum(sorted(z)[:b-h]) >= GRID
                    counts += 1
    return counts


def rectangular():
    # One outside player's multiplier, scaled to integers, is GRID minus
    # the sum of the included coordinates.
    data = kernel((2, 2, 2))
    count = 0
    for b in range(1, 4):
        # Only b outside players can reveal a sign in the first b stars.
        for masks in combinations(range(1, 8), b):
            fixed = (7 ^ ((1 << b)-1),) * 3
            value = 0
            for z, w in data.items():
                factors = [GRID - sum(x for i, x in enumerate(z) if mask >> i & 1)
                           for mask in masks+fixed]
                value += w * prod(factors)
            assert value == 0
            count += 1
    # Six outside players reveal two games per star.
    control = sum(w*prod((GRID-x)**2 for x in z) for z, w in data.items())
    assert control != 0
    return count, control


def grouping():
    # Include all families of failures, even with nested members.
    masks = range(1, 8)
    nonzero = 0
    for flags in range(1, 128):
        bad = [u for u in masks if flags >> (u-1) & 1]
        for B in masks:
            coeff = defaultdict(int)
            for r in range(1, len(bad)+1):
                for family in combinations(bad, r):
                    depth = tuple(max((3-u.bit_count() for u in family if u >> i & 1),
                                      default=-1) for i in range(3) if B >> i & 1)
                    if min(depth) >= 0:
                        coeff[depth] += (-1)**(r+1)
            for depth, c in coeff.items():
                if c:
                    assert abs(c) <= 1 << B.bit_count()
                    assert all(u & B for u in bad)
                    assert any(3-u.bit_count() == max(depth) for u in bad)
                    nonzero += 1
    return nonzero


if __name__ == "__main__":
    for degrees in ((2,), (3, 4), (2, 2, 2), (2, 3, 4)):
        print("Orders", degrees, "face support checks", faces(degrees))
    total, control = rectangular()
    print("Rectangle cancellations", total, "control beyond degree range", control)
    print("Nonzero grouped coefficients across 127 families", grouping())
