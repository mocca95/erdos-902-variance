"""Exact finite checks and a numerical illustration. Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, log


if not __debug__:
    raise RuntimeError("Enable assertions")


def priority_checks():
    # The ratio test with arbitrary p and all k in the small grid.
    comparisons = 0
    for p in (Fraction(3, 8), Fraction(2, 5), Fraction(1, 2)):
        def mass(n, i):
            return comb(n, i)*p**i*(1-p)**(n-i)

        for n in range(2, 36):
            cdf = []
            for j in range(n+1):
                row = [Fraction(0)]
                for i in range(j+1):
                    row.append(row[-1] + mass(j, i))
                cdf.append(row)
            for k in range(1, n):
                for r in range(1, k+1):
                    assert cdf[n-r][k-r+1] <= (k/(n*p))**r * cdf[n][k+1]
                    comparisons += 1
    print("rational binomial tail comparisons", comparisons)

    # Exhaust target choices when every compulsory request must be met.
    # This tests the deterministic invariant, with no cap on the requests.
    for q, n, k in ((7, 2, 1), (19, 3, 1), (19, 3, 2)):
        squares = {i*i % q for i in range(1, q)}
        players = range(q)
        checked = complete = blocked = 0

        def extend(prefix, group):
            nonlocal checked, complete, blocked
            left = n-len(prefix)
            scores = {x: sum((x-y) % q in squares for y in prefix) for x in group}
            assert all(score >= k-left for score in scores.values())
            checked += 1
            if left == 0:
                complete += 1
                return
            compulsory = [x for x in group if scores[x] == k-left]
            choices = [y for y in players if y not in prefix
                       and all((x-y) % q in squares for x in compulsory)]
            if not choices:
                blocked += 1
            for y in choices:
                extend(prefix+(y,), group)

        for group in combinations(players, 2):
            extend((), group)
        assert complete > 0
        print("priority", q, n, k, "prefixes", checked, "complete", complete,
              "no choice", blocked)


def tests(q, n):
    # Prime q congruent to 3 mod 4. A bit represents a player.
    squares = {i*i % q for i in range(1, q)}
    players = range(q)
    incoming = [sum(1 << ((v-s) % q) for s in squares) for v in players]
    for v, w in combinations(players, 2):
        assert ((incoming[v] >> w) ^ (incoming[w] >> v)) & 1
    universe = (1 << q) - 1
    counts = {0: q}
    minima = []
    probes = 0
    for d in range(1, n+1):
        layer = {}
        for target in combinations(players, d):
            pred = universe
            for v in target:
                pred &= incoming[v]
            assert pred
            layer[sum(1 << v for v in target)] = pred.bit_count()
        minima.append(min(layer.values()))
        counts.update(layer)
    for T, m in counts.items():
        if T.bit_count() >= n:
            continue
        assert m >= n+1
        after = [counts[T | (1 << v)] for v in players]
        assert q * comb(m-min(after), n) >= comb(m, n)
        assert sum(comb(m-i, n) for i in after) >= comb(m, n)
        for i in after:
            assert comb(m-i, n)*m**n <= comb(m, n)*(m-i)**n
            assert 4*i*(m-i) <= m*m
            probes += 1
    # Rational slopes numer / denom for the distance penalty (10).
    changes = moves = inequalities = 0
    for d in (n-1, n):
        layer = [v for v in counts if v.bit_count() == d]
        for numer, denom in ((1, 3), (1, 1), (3, 2)):
            solutions = set()
            for old in layer:
                best = min(layer, key=lambda U: denom*counts[U]
                           + numer*(old & ~U).bit_count())
                solutions.add(best)
                changes += old != best
                moves += 1
            for best in solutions:
                for U in layer:
                    assert denom*(counts[best]-counts[U]) <= numer*(best & ~U).bit_count()
                    inequalities += 1
    print("order", q, "minima", minima, "probes", probes, "penalties", moves,
          "changed", changes, "comparisons", inequalities)


def partitions(n, least=1):
    if n == 0:
        yield ()
    for first in range(least, n+1):
        for rest in partitions(n-first, first):
            yield (first, *rest)


def weighted_trials():
    configs = bounds = equalities = 0
    for n in range(1, 21):
        for weights in partitions(n):
            m = len(weights)
            # Counts by number of lost trials and number of actual losses.
            hist = Counter({(0, 0): 1})
            for w in weights:
                hist += Counter({(i+1, j+w): v for (i, j), v in hist.items()})
            assert hist.total() == 1 << m
            configs += 1
            for a, b in ((1, 10), (1, 4), (1, 3), (9, 20), (49, 100)):
                k = max(0, a*m//b - 1)
                total = comb(m, k)
                good = sum(v for (i, j), v in hist.items() if i == k and b*j < a*n)
                assert a*m*good >= (a*m-b*k)*total
                assert m*good >= total
                equalities += m*good == total
                bounds += 1
    print("multiplicity patterns", configs, "conditional bounds", bounds,
          "equalities for 1/m", equalities)


def cutoff_example():
    # Exploratory floating-point values, not used in any proof.
    def F(x):
        if x <= 1:
            return 0.
        return log(x) + (x-1)*log(1+1/(x-1))

    for C in (0.78, 1., 2., 10.):
        values = []
        for depth in (1, 8, 14):
            x = C * (1 << depth)
            for _ in range(depth):
                lo, hi = 0., x-1
                for _ in range(60):
                    mid = (lo+hi)/2
                    if F(x)-F(x-mid) < log(2):
                        lo = mid
                    else:
                        hi = mid
                x = lo
            values.append(round(x, 5))
        print("numerical C", C, "inverse at depths 1, 8, 14", *values)


if __name__ == "__main__":
    priority_checks()
    tests(7, 2)
    tests(19, 3)
    weighted_trials()
    cutoff_example()
