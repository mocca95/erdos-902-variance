"""Exact local exchange costs after an anchored pair in Paley tournaments.

For a fixed prefix {0,1}, adjoining b outside players to its common
predecessors, minimize the number of original players needed to hit
the common predecessor set of EVERY pair of targets.
"""
from functools import lru_cache
from itertools import combinations
from collections import Counter
if not __debug__:
    raise RuntimeError("Run without -O")


def inspect(M):
    qr = {j*j % M for j in range(1, M)}
    assert len(qr) == (M-1)//2 and not qr & {-j % M for j in qr}
    pred = [sum(1 << ((i-j) % M) for j in qr) for i in range(M)]
    P = (0, 1)
    R = pred[0] & pred[1]
    outside = [i for i in range(M) if not (R >> i) & 1]
    constraints = [pred[i] & pred[j] for i, j in combinations(range(M), 2)]
    assert all(c & R for c in constraints)
    print("order", M, "initial", R.bit_count())

    @lru_cache(maxsize=16384)
    def minhit(family):
        if not family:
            return 0
        # A forced singleton must be retained. Each step discards every
        # constraint already covered by the chosen points.
        forced = 0
        for a in family:
            if a.bit_count() == 1:
                forced |= a
        if forced:
            return forced | minhit(tuple(a for a in family if not a & forced))
        a = min(family, key=int.bit_count)
        best = R
        while a:
            b = a & -a
            a ^= b
            opt = b | minhit(tuple(x for x in family if not x & b))
            if opt.bit_count() < best.bit_count():
                best = opt
        return best

    for size in range(3):
        freq = Counter()
        best = M+1
        for X in combinations(outside, size):
            mask = sum(1 << x for x in X)
            residual = sorted(set((c & R) for c in constraints if not c & mask),
                              key=int.bit_count)
            minimal = []
            for a in residual:
                if all(b & a != b for b in minimal):
                    minimal.append(a)
            chosen = mask | minhit(tuple(sorted(minimal)))
            m = chosen.bit_count()
            assert all(c & chosen for c in constraints)
            assert chosen & ~R == mask
            freq[m] += 1
            if m < best:
                best = m
                witness = [i for i in range(M) if chosen & (1 << i)]
        print("outside",size,"distribution",sorted(freq.items()),
              "minimum",best,"witness",witness)


for order in [67, 71, 79, 83]:
    inspect(order)
