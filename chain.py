"""Finite checks for the nested construction. Python 3.10+, no dependencies."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def templates(n, counts, outside):
    # Small models with arbitrary shell counts satisfying the doubling rule.
    b = len(counts) + 1
    prefix = set(range(n - 1))
    first = set(range(n - 1, 2 * n))
    rows = {1: first}
    loss = {}
    for s, count in enumerate(counts, 2):
        new = set(range(2 * n, 2 * n + count))
        assert count >= 2 * len(rows[s - 1] - first)
        loss.update({v: n - s for v in new - rows[s - 1]})
        rows[s] = first | new
    pool = set(range(2 * n + counts[-1], 2 * n + counts[-1] + outside))
    vertices = prefix | rows[b] | pool
    base = set(range(n - b))
    for s in range(1, b + 1):
        segment = set(range(n - s))
        # Prefix players outside the segment lose to its first member.
        actual = first | {v for v in loss if loss[v] not in segment}
        assert base <= segment and actual == rows[s]
        if s > 1:
            assert {v for v in rows[s] - first if loss[v] == n - s} == rows[s] - rows[s - 1]

    # Count single-loss choices directly. The remaining free games are fair.
    totals = [0, 0, 0, 0, 0]
    for size in range(n - b, n + 1):
        for tup in combinations(sorted(vertices), size):
            test = set(tup)
            free = len(test - prefix - first)
            available = sum(z not in test for z in first)
            if not base <= test:
                pairs = sum(z not in test and a not in test for z in first for a in base)
                prob = Q(pairs, len(first) * len(base) * 2**free)
                assert prob >= Q(1, 2**size)
                totals[0] += 1
                continue
            if prefix <= test:
                assert len(test - prefix) <= 1
                totals[1] += 1
                continue
            s = n - min(prefix - test)
            segment = set(range(n - s))
            d = len(test - segment)
            if not d:
                assert segment == test
                totals[2] += 1
                continue
            extra = bool((test - segment) & prefix)
            candidates = rows[s] - (rows[s - 1] if extra else first) - test
            passed = sum(loss[v] not in test for v in candidates)
            mean = Q(passed * available, len(first) * 2**free)
            assert mean >= Q(counts[s - 2] - 2 * d, 2**d)
            totals[3 + extra] += 1
    assert min(totals) > 0
    print('template', n, b, len(vertices), 'vertices, tests by case', *totals, 'total', sum(totals))


def profiles(n):
    assert n & (n - 1) == 0
    b = n - 4 * (n.bit_length() - 1)
    K, scale = 10**4, 10**13
    # ln(2) = 2 atanh(1/3). Bound the omitted tail by a geometric series.
    lower = sum(Q(2, (2*i+1)*3**(2*i+1)) for i in range(20))
    upper = lower + Q(9, 4*3**41)
    L = int(scale * lower)
    assert L + 1 > scale * upper
    sqrt = [isqrt(r * scale**2) for r in range(n + 1)]
    for stagger in (False, True):
        previous = 2
        low, high = {}, {}
        pairs = plateau = 0
        for r in range(2, b + 1):
            jump = previous + isqrt(isqrt(previous))
            if r == jump:
                previous = jump
            g = previous if stagger and (n - r)**4 > n**3 else r
            assert 0 <= r - g and (r - g)**4 <= r
            if r > 2:
                assert 0 <= g - last <= 1 + isqrt(isqrt(r))
                plateau += int(g == last)
            last = g
            # Integer lower and upper enclosures for scale*h_r.
            low[r] = L*g + K*sqrt[r]
            high[r] = (L+1)*g + K*(sqrt[r]+1)
            assert low[r] >= (L+1)*r + (K-1)*(sqrt[r]+1)
            assert n*low[r] >= r*((L+1)*n + K*(sqrt[n]+1))
            for a in range(2, r):
                d = r - a
                diff = low[r] - high[a]
                assert diff > 0
                # Check the uniform margin and lower bound in (4), per nd.
                assert n*2**a*diff >= 100*(n+3)*scale
                num = 49*2**a*diff**2
                den = 100*scale*d*high[r]
                if d < 2*a:
                    assert num > 2*den
                else:
                    assert 100*scale*num >= 129*(L+1)*den
                pairs += 1
        print('profile', 'staircase' if stagger else 'linear', 'n', n, 'b', b,
              'plateaus', plateau, 'ordered levels', pairs)


if __name__ == '__main__':
    for args in [(4, [3, 7], 3), (5, [4, 10], 4), (5, [3, 6, 13], 3)]:
        templates(*args)
    for n in (64, 256, 1024):
        profiles(n)
