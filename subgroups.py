"""Finite incidence and probability checks for subgroups.md, Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from cayley import connection_masks

if not __debug__:
    raise RuntimeError("Run without -O")


def group_check(add, order):
    G = range(order)
    table = [[add(x, y) for y in G] for x in G]
    add = lambda x, y: table[x][y]
    inv = [next(b for b in G if not add(a, b)) for a in G]
    full, masks = connection_masks(inv)

    def left(x, A):
        return frozenset(add(x, a) for a in A)

    def success(A):
        out = full
        for a in A:
            out &= masks[a]
        return out

    def subgroup(gens):
        H = {0}
        queue = [0]
        for x in queue:
            for g in gens:
                y = add(g, x)
                if y not in H:
                    H.add(y)
                    queue.append(y)
        return frozenset(H)

    assert order <= 27
    subgroups = {subgroup(g) for g in combinations(G, 3)} | {frozenset({0})}
    counts = sorted(Counter(map(len, subgroups)).items())
    examples = set()
    for H in subgroups:
        if len(H) in (1, order):
            continue
        cosets = {frozenset(add(h, a) for h in H) for a in G}
        assert len(cosets)*len(H) == order
        for r in range(1, min(3, len(cosets)-1)+1):
            for parts in combinations(cosets, r):
                examples.add(frozenset.union(*parts))

    failures = {}
    holes = extras = unions = 0
    for P in examples:
        base = {left(x, P) for x in G}
        J = frozenset(x for x in G if left(x, P) == P)
        h = len(J)
        r, rem = divmod(len(P), h)
        assert not rem and len(base)*h == order
        assert all(2*r*len(P-B) >= h for B in base if B != P)
        assert all(sum(a in B for B in base) == r for a in G)
        if len(P) == 3 and 0 in P:
            assert P in subgroups
            miss = full
            for B in base:
                miss &= ~success(B)
            failures[tuple(sorted(P))] = miss

        # Exact incidence bound for every subcollection of up to 3 translates.
        for t in range(1, min(3, len(base))+1):
            for block in combinations(base, t):
                assert len(frozenset.union(*block)) >= t*h
                unions += 1
        # The holes and single extra wins are checked on clean cosets only.
        if len(P) > 6:
            continue
        for a in G:
            for x in G:
                positions = left(x, P | frozenset(add(j, a) for j in J))
                if not success(positions):
                    continue
                required = left(x, P)
                if a in P:
                    disjoint = 0
                    for j in J:
                        hole = add(add(x, j), a)
                        event = success(required - {hole}) & ~masks[hole]
                        assert not (event & disjoint)
                        disjoint |= event
                    assert (disjoint.bit_count() << len(P)) == h*full.bit_count()
                    holes += 1
                else:
                    winner = 0
                    for j in J:
                        winner |= success(required | {add(add(x, j), a)})
                    assert Q(winner.bit_count(), full.bit_count()) == (
                        Q(1, 2**len(P))*(1-Q(1, 2**h)))
                    extras += 1
    print("Order", order, "subgroups", counts, "coset unions", len(examples))
    print("Incidence bounds", unions, "holes", holes, "extras", extras)
    assert holes > 0
    return failures, extras


def interpolate(failure, order):
    """Identify inverse-pair bits one at a time in two independent copies."""
    d = order//2
    laws = {}
    for H, vector in failure.items():
        data = [[(vector >> i) & 1 for i in range(1 << d)]]
        for j in range(d):
            law = data[-1]
            data.append([a+b for a, b in zip(law[::2], law[1::2])])
        laws[H] = data[::-1]
    changes = Counter()
    pairs = 0
    for A, B in combinations(laws.values(), 2):
        numerator = A[0][0]*B[0][0]
        for j in range(1, d+1):
            a, b = A[j], B[j]
            fresh = sum(x*y for x, y in zip(a, b))
            delta = sum((x-y)*(z-w) for x, y, z, w in
                        zip(a[::2], a[1::2], b[::2], b[1::2]))
            assert 2*fresh-numerator == delta
            changes[(delta > 0) - (delta < 0)] += 1
            numerator = fresh
        pairs += 1
    assert sum(changes.values()) == d*pairs
    print("Pairs of subgroup tests", pairs, "changes (-,0,+)",
          [changes[i] for i in (-1, 0, 1)])


def semidirect(a, b):
    i, x = divmod(a, 7)
    j, y = divmod(b, 7)
    return 7*((i+j) % 3) + (x + (1 << i)*y) % 7


def vector(a, b):
    return sum(k*((a//k + b//k) % 3) for k in (1, 3, 9))


def gaussian(m, d):
    count = prod(Q(3**m - 3**j, 3**d - 3**j) for j in range(d))
    assert count.denominator == 1
    return count.numerator


if __name__ == "__main__":
    total = 0
    for law, order in [(semidirect, 21), (vector, 27)]:
        failures, extras = group_check(law, order)
        if order == 27:
            assert len(failures) == gaussian(3, 1)
        interpolate(failures, order)
        total += extras
    assert total > 0
    for m in (3, 8, 15):
        for d in range(m+1):
            assert gaussian(m, d) == gaussian(m, m-d)
        print("Subspaces", m, "dimensions 0 through", m,
              "total", sum(gaussian(m, d) for d in range(m+1)))
