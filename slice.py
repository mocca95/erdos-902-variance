"""Small subspaces, table multiplicity and two-test guard probabilities."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def dot(x, y):
    return (x & y).bit_count() & 1


def span(rows):
    space = {0}
    for v in rows:
        space |= {x ^ v for x in space}
    return frozenset(space)


def spaces(d):
    return {span(rows) for rows in product(range(2**d), repeat=d)}


def subspaces():
    checks = count = 0
    d = 4
    V = range(2**d)
    for W in spaces(d):
        count += 1
        U = [x for x in V if all(not dot(w, x) for w in W)]
        assert len(U)*len(W) == len(V)
        for weights in ([1]*16, [1+(x % 3) for x in V], [100+(x == 0) for x in V]):
            total = sum(weights)
            hats = [F(sum((-1)**dot(w, x)*weights[x] for x in V), total) for w in V]
            bias = max(map(abs, hats[1:]))
            density = F(sum(weights[x] for x in U), total)
            assert abs(density - F(1, len(W))) <= bias
            alpha, beta = F(77, 100), F(1, 100)
            for z in V:
                avg = F(sum((-1)**dot(z, x)*weights[x] for x in U), total)
                assert avg == sum(hats[z ^ w] for w in W)/len(W)
                if z not in W:
                    assert abs(avg) <= bias
                    prob = sum(weights[x]*(beta if dot(x, z) else alpha)
                               for x in U)/(density*total)
                    assert 2*prob <= alpha+beta+(alpha-beta)*bias/density
                checks += 1
    print("Subspaces", count, "restricted character checks", checks)


def main_tags():
    """Exhaustive games on a two-dimensional subspace of a three-dimensional space."""
    V = range(8)
    U = span((1, 6))
    W = [v for v in V if all(not dot(v, u) for u in U)]
    tested = strict = 0
    for rows in product(sorted(U), repeat=3):
        # Offsets are absorbed by permuting the two entries of a table.
        for weights in ((0, 1, 1, 0), (1, 3, 3, 1), (1, 0, 0, 1)):
            covered = first = 0
            for tables in product(range(4), repeat=3):
                mass = prod(weights[t] for t in tables)
                winners = {x for x in V if all((t >> dot(v, x)) & 1
                                                for t, v in zip(tables, rows))}
                assert len(winners) % len(W) == 0
                assert all(x ^ z in winners for x in winners for z in W)
                covered += mass*bool(winners)
                first += mass*len(winners)
            assert first*8 == len(V)*sum(weights)**3
            assert covered*len(W) <= first
            strict += covered*len(W) < first
            tested += 1
    print("Main tag bounds", tested, "strict", strict)


def collisions():
    """Two target lists of length three. Multiplicities include all map kernels."""
    tests = erased = 0
    n = 3
    for k in range(n+1):
        for diffs in product(range(4), repeat=n-k):
            for A in product(range(4), repeat=2):
                first = {(j, (0, 0)) for j in range(n)}
                second = {(j, tuple(dot(a, v) for a in A)) for j, v in enumerate(diffs)}
                second |= {(n+j, (0, 0)) for j in range(k)}
                cost = len(second-first)
                assert len(first | second) == n+cost
                if cost <= 1:
                    kept = span(v for j, v in enumerate(diffs)
                                if (j, (0, 0)) in second)
                    assert all(not dot(a, v) for v in kept for a in A)
                    erased += 1
                for p in (F(1, 2), F(2, 5)):
                    both = p**len(first | second)
                    miss = 1-2*p**n+both
                    assert miss/(1-p**n)**2 <= 1+p**n*F(1, 2**cost)/(1-F(1, 2**n))**2
                tests += 1
    print("Guard collisions", tests, "at most one private index", erased)


def deletions():
    """All difference lists in dimension three, after up to one deletion."""
    d, n, s, r = 3, 5, 1, 2
    W = [w for w in spaces(d) if len(w) == 2**(r-1)]
    bad = 0
    for differences in product(range(2**d), repeat=n):
        small = min(len(span(differences[:j]+differences[j+1:]))
                    for j in range(n)) < 2**r
        if small:
            assert any(sum(x not in w for x in differences) <= s for w in W)
        bad += small
    bound = comb(n, s)*len(W)*2**((r-1)*(n-s)+s*d)
    assert bad == 2948 and bad <= bound == 4480 < 2**(d*n)
    print("Lists of differences", 2**(d*n), "exceptional", bad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    subspaces()
    main_tags()
    collisions()
    deletions()
