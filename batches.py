"""Finite checks for the missing-label team argument. Python 3.10+."""

from collections import Counter
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


@lru_cache(maxsize=256)
def affine_span(points):
    if not points:
        return set()
    a = min(points)
    span = {a}
    for v in points:
        span |= {w ^ v ^ a for w in span}
    return span


@lru_cache(maxsize=256)
def walsh(f):
    a = list(f)
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2*h):
            for j in range(i, i+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
        h *= 2
    return a


def shift_checks():
    n = 8
    counts = [0]*5
    for mask in range(1, 1 << n):
        X = frozenset(i for i in range(n) if mask >> i & 1)
        if len(affine_span(X)) != n:
            continue
        counts[0] += 1
        # The 4th moment for indicators in dimension three.
        f = tuple((mask >> i) & 1 for i in range(n))
        w = walsh(f)
        moment = sum(a**4 for a in w)
        assert moment == n*sum(f[i]*f[j]*f[k]*f[i ^ j ^ k]
                               for i, j, k in product(range(n), repeat=3))
        # Uniform affine map from three bits to three bits.
        total = 0
        for a, b, c in product(range(n), repeat=3):
            directions = (0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c)
            for x in range(n):
                y = tuple(f[x ^ v] for v in directions)
                Y = frozenset(i for i in range(n) if y[i])
                F = walsh(y)
                total += sum(z**4 for z in F)
                counts[1] += 1
                if len(affine_span(Y)) != n:
                    assert max(map(abs, F[1:])) == F[0]
                    counts[2] += 1
                else:
                    assert max(map(abs, F[1:])) < F[0]
                    Z = frozenset(x ^ directions[i] for i in Y)
                    covered = frozenset(affine_span(Z))
                    for target in range(n):
                        hit = next((target ^ v for v in directions if target ^ v in X), None)
                        if hit is not None:
                            assert target in affine_span(covered | {hit})
                            counts[3] += 1
                        else:
                            counts[4] += 1
        # For a sampled triple in the argument of the fourth moment, the
        # domain points are distinct with probability 42/64. They all
        # coincide with probability 1/64 and have two values otherwise.
        assert n*n*total == n**4*(42*moment + n**3*len(X) + 21*n**2*len(X)**2)
    print("spanning domains, affine maps, failures to span, successful lifts, misses")
    print(*counts)


def batch_checks():
    # Candidate labels x in F_2^5 and source y in F_2^4. A game is
    # specified by the 5-bit word of coefficients for (1,y) at each x.
    k = 2
    words = []
    bins = Counter()
    for r in range(6):
        for offset in range(32):
            image = [offset ^ (x & ((1 << r)-1)) for x in range(32)]
            ones = image.count(1)
            assert ones in (0, 1 << (5-r))
            bad = int(r <= 2*k and ones > 0)
            if not bad:
                assert (ones << (2*k)) <= 32
            tests = [sum(1 << x for x, word in enumerate(image)
                         if (word & (1+2*y)).bit_count() & 1) for y in range(16)]
            wins = tuple(sum((t >> x) & 1 for t in tests) for x in range(32))
            assert all(a in (0, 8, 16) for a in wins)
            assert wins.count(16) == ones
            words.append((bad, tests, wins))
            bins[bad] += 1
    cases = 0
    for (a, s, w), (b, t, z) in product(words, repeat=2):
        hit = sum((x & y).bit_count() for x in s for y in t)
        assert hit == sum(x*y for x, y in zip(w, z))
        # E Z <= 2^(-k+a+b) + k 2^(-2k), in exact integers.
        assert hit*(1 << (2*k)) <= 32*16**2*((1 << (k+a+b))+k)
        cases += 1
    # Exact counts of ordered probe lists via affine dimension.
    for r in range(2*k+1):
        dp = Counter({0: 1 << r})
        for _ in range(2*k+2):
            new = Counter()
            for d, v in dp.items():
                new[d] += v*(1 << d)
                if d < r:
                    new[d+1] += v*((1 << r)-(1 << d))
            dp = new
        assert sum(dp.values()) == 1 << (r*(2*k+3))
        assert 2*dp[r] >= sum(dp.values())
    print("good maps, bad maps, batch pairs, probe dimensions")
    print(bins[0], bins[1], cases, 2*k+1)


if __name__ == "__main__":
    shift_checks()
    batch_checks()
