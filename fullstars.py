"""Small exact checks for the row decomposition used in fullstars.md."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb

if not __debug__:
    raise RuntimeError('Run without -O')


def walsh(values):
    width = 1
    while width < len(values):
        for lo in range(0, len(values), width*2):
            for i in range(lo, lo+width):
                x, y = values[i], values[i+width]
                values[i], values[i+width] = x+y, x-y
        width *= 2
    return values


def spectrum(a, b, cutoff, m):
    # Bits are loss indicators. For a test observable on compressed rows,
    # group Walsh coefficients by the row supports used on each side.
    size = 1 << (a+b)
    active = [x for x in range(size) if x.bit_count() <= cutoff]
    q = Q(len(active), size)
    p = max(Q(sum(comb(h, i) for i in range(cutoff+1)), 2**h) for h in (a, b))
    assert p / (1-q) < 1

    def observe(x):
        return x+1 if x.bit_count() <= cutoff else 0

    def value(rows):
        code = sum((3**i)*observe(x) for i, x in enumerate(rows))
        return (code**2+3*code+2) % 5 - 2

    values = [value(rows) for rows in product(range(size), repeat=m)]
    power = Q(sum(x*x for x in values), len(values))
    coefficients = walsh(values)
    norms, blocks = {}, {}
    for idx, w in enumerate(coefficients):
        U = V = 0
        for r in range(m):
            mask = (idx >> (r*(a+b))) & (size-1)
            if mask & ((1 << a)-1):
                U |= 1 << r
            if mask >> a:
                V |= 1 << r
        term = Q(w*w, len(values)**2)
        norms[U|V] = norms.get(U|V, 0) + term
        blocks[U,V] = blocks.get((U,V), 0) + term
    assert all(blocks.values())
    assert sum(norms.values()) == power
    for R, norm in norms.items():
        assert norm <= 4*(4*q)**R.bit_count()
    for (U,V), norm in blocks.items():
        assert norm <= norms[U|V]*(p/(1-q))**(U^V).bit_count()
    return len(values), len(blocks)

def changes():
    # Exhaust every initial external row and sequence of at most two
    # toggles. A predecessor of a list missing at most two positions
    # must start with at most four losses on the free positions.
    size = 8
    steps = [0] + [1 << i for i in range(size)]
    count = 0
    for losses, first, second in product(range(1 << size), steps, steps):
        for miss in range(3):
            for subset in combinations(range(size), miss):
                kept = ((1 << size)-1) ^ sum(1 << i for i in subset)
                if (losses ^ first ^ second) & kept == 0:
                    assert losses.bit_count() <= miss+2
                    count += 1
    return count


def covers():
    # All edge sets on six vertices with a cover of size at most two.
    # Check that intersections used by two choices of representatives
    # contain all the edges needed by the two functions.
    n = 6
    edges = list(combinations(range(n), 2))
    E = [sum(1 << i for i, (a, b) in enumerate(edges)
             if (1 << a | 1 << b) & A) for A in range(1 << n)]
    small = [A for A in range(1 << n) if A.bit_count() <= 2]
    count = 0
    for A, B, C, D in product(small, repeat=4):
        H = E[A] & E[B]
        J = E[C] & E[D]
        shared = E[A|C] & E[B|D]
        assert shared & (H | J) == H | J
        count += 1
    return count


if __name__ == '__main__':
    for args in [(2, 2, 0, 3), (2, 3, 0, 3), (3, 3, 1, 2), (4, 4, 1, 2)]:
        print("Block sizes, cutoff, rows", args, "assignments and support pairs", spectrum(*args))
    print("Successful row changes and missing positions checked", changes())
    print("Representative comparisons", covers())
