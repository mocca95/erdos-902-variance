"""Direct checks of prefix thinning at orders 7 and 19."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check(M, n, s):
    qr = {j*j % M for j in range(1, M)}
    assert len(qr) == (M-1)//2 and not qr & {-j % M for j in qr}
    pred = [sum(1 << ((i-j) % M) for j in qr) for i in range(M)]
    r = n-s
    # f(1) = 3 by a cycle, f(2) >= 7 by m_1 >= 3, with equality at order 7.
    minimum = {1: 3, 2: 7}[r]

    def D(T):
        res = (1 << M)-1
        for y in T:
            res &= pred[y]
        return res

    tests = {T: D(T) for T in combinations(range(M), n)}
    assert min(tests.values()) > 0
    used = set()
    packings = 0
    deleted = hits = inequalities = 0
    for P in combinations(range(M), s):
        W = D(P)
        players = [y for y in range(M) if W >> y & 1]
        m = len(players)
        family = set()
        for A in combinations(players, r):
            T = tuple(sorted(P+A))
            assert T not in used
            used.add(T)
            H = D(A) & W
            assert H == tests[T]
            family.add(H)
        hist = Counter(H.bit_count() for H in family)
        keep = W
        table = Counter()
        while True:
            restored = keep
            lost = 0
            for H in family:
                if not H & keep:
                    restored |= H & -H
                    lost += 1
            assert all(H & restored for H in family)
            assert minimum <= restored.bit_count() <= keep.bit_count()+lost
            if lost == 0:
                hits += 1
            deleted += 1
            table[keep.bit_count(), lost, restored.bit_count()] += 1
            if not keep:
                break
            keep = (keep-1) & W
        assert sum(table.values()) == 1 << m
        # For each threshold generate every disjoint union. Maximality
        # means that its complement contains no further eligible set.
        eligible = set()
        unions = {0}
        max_free = {}
        for k in range(1, m+1):
            for H in family:
                if H.bit_count() == k:
                    eligible.add(H)
                    unions |= {u | H for u in unions if not u & H}
            largest = 0
            U = W
            while True:
                if not any(U & H == H for H in eligible):
                    largest = max(largest, U.bit_count())
                if not U:
                    break
                U = (U-1) & W
            max_free[k] = largest
            for u in unions:
                if all(u & H for H in eligible):
                    assert (W ^ u).bit_count() <= largest
                    packings += 1
        for p in (Q(1,10), Q(1,2), Q(9,10)):
            added = cost = 0
            for (size, lost, final), count in table.items():
                weight = count*(1-p)**size*p**(m-size)
                added += (final-size)*weight
                cost += lost*weight
            assert cost == sum(p**j*v for j,v in hist.items())
            assert minimum-(1-p)*m <= added <= cost
            for k in range(1, m+1):
                small = sum(v for j,v in hist.items() if j <= k)
                assert small >= m-(m-minimum)/p-comb(m,r)*p**k
                assert max_free[k] <= (m-minimum)/p+comb(m,r)*p**k
                inequalities += 1
    print("M n s", M, n, s, "split tests", len(used), "retained subsets",
          deleted, "hitting sets", hits, "checks each of (4) and (6)", inequalities,
          "maximal unions", packings)


if __name__ == "__main__":
    for case in [(7,2,1), (19,3,1), (19,3,2)]:
        check(*case)
