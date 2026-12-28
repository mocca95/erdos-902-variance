"""Direct tests of pairwise intersection and removable rows after half a test.

Translation symmetry permits anchoring the first prefix at zero.
All conclusions are finite, for the specified Paley tournaments only.
"""
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def inspect(M, n):
    qr = {j*j % M for j in range(1, M)}
    assert len(qr) == (M-1)//2 and not qr & {-j % M for j in qr}
    pred = [sum(1 << ((i-j) % M) for j in qr) for i in range(M)]

    def winners(T):
        R = (1 << M)-1
        for x in T:
            R &= pred[x]
        return R

    counts = Counter(winners((0,) + rest).bit_count()
                     for rest in combinations(range(1, M), n-1))
    print("order", M, "n", n, "anchored full tests", sorted(counts.items()))
    if counts[0]:
        print("Not S_n")
        return
    k = n//2
    completions = [winners(T) for T in combinations(range(M), n-k)]
    assert len(completions) == comb(M, n-k)
    cores, pairs, degrees = Counter(), Counter(), Counter()
    for tail in combinations(range(1, M), k-1):
        R = winners((0,)+tail)
        req = Counter(R & U for U in completions)
        assert not req[0]
        forced = 0
        for x in range(M):
            if R & (1 << x):
                degrees[req[1 << x]] += 1
                if req[1 << x]:
                    forced |= 1 << x
        residual = {a for a in req if not a & forced}

        def minhit(family):
            if not family:
                return 0
            a = min(family, key=int.bit_count)
            opts = [1 << x for x in range(M) if a & (1 << x)]
            return 1+min(minhit({b for b in family if not b & e}) for e in opts)

        needed = forced.bit_count() + minhit(residual)
        cores[(R.bit_count(), forced.bit_count(), needed)] += 1
        for a, freq in req.items():
            pairs[a.bit_count()] += freq
    print("prefix size",k,"(rows, forced, min retained):", sorted(cores.items()))
    print("intersection histogram", sorted(pairs.items()))
    print("private completions per incident row", sorted(degrees.items()))


for order, n in [(7, 2), (19, 3), (67, 4), (71, 4), (79, 4), (83, 4), (103, 4)]:
    inspect(order, n)
