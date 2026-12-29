"""Small exact tests for cluster.md, Python 3.10+.

The dimensions exercise the identities and rank choices. The asymptotic
hypotheses on sizes are not assumed in these finite tests.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def dot(x, y):
    return (x & y).bit_count() & 1


def span(rows):
    v = {0}
    for x in rows:
        v |= {x ^ y for y in v}
    return frozenset(v)


def image(rows, d):
    return frozenset(sum(dot(x, y) << j for j, y in enumerate(rows))
                     for x in range(1 << d))


def subspaces(d, k):
    return sorted({span(rows) for rows in combinations(range(1, 1 << d), k)
                   if len(span(rows)) == 1 << k}, key=sorted)


def adaptive_blocks():
    # Three disjoint sets of three last coordinates, then three prefix axes.
    # Work with coordinate subspaces, represented by masks. Prefix images
    # either live on their own axes or send one constraint to the next group.
    images = [7 << (3 * i) for i in range(3)]
    spaces = [sum(1 << j for j in c) for c in combinations(range(9), 3)]
    checks = cascades = exceptions = 0
    for prefixes in ((512, 1024, 2048), (8, 64, 1)):
        @cache
        def close(mask):
            exceptional = []
            while True:
                for i, block in enumerate(images):
                    if i not in exceptional and (block & ~mask).bit_count() < 2:
                        exceptional.append(i)
                        mask |= block | prefixes[i]
                        break
                else:
                    return mask, exceptional

        @cache
        def choose(mask, prev):
            w, exceptional = close(mask)
            for x in range(1, 1 << 12):
                if x & w or x == prev:
                    continue
                if all((x & block) not in (0, prev & block)
                       for i, block in enumerate(images) if i not in exceptional):
                    return x
            raise AssertionError("no independent direction")

        for a, b in product(spaces, repeat=2):
            x = choose(a, 0)
            y = choose(b, x)
            assert x != y and not (x & a or y & b)
            for k, z in ((a, x), (b, y)):
                w, exc = close(k)
                assert z & w == 0
                exceptions += len(exc)
                cascades += len(exc) > 1
            for i in range(len(images)):
                assert any(not dot(x, prefixes[i] ^ (q << (3 * i)))
                           and not dot(y, prefixes[i] ^ (q << (3 * i)))
                           for q in range(8))
            checks += 1
    assert cascades
    print("ordered block pairs", checks, "exceptions", exceptions, "cascades", cascades)


def two_lists():
    # For every possible difference y of right sides, count the fair bits
    # whose two systems are both solvable. Compare with (2) before averaging
    # over the target perturbations.
    d, n = 2, 3
    spaces = [s for k in range(d + 1) for s in subspaces(d, k)]
    checks = outside = 0
    for w in product(range(4), repeat=n):
        base = image(w, d)
        for space in spaces:
            images = Counter(image(tuple(x ^ y for x, y in zip(w, c)), d)
                             for c in product(space, repeat=n))
            p_star = Q(max(map(len, images)), 1 << n)
            for y in range(1 << n):
                hits = sum(mass * sum((b ^ y) in im for b in im)
                           for im, mass in images.items())
                q = Q(hits, images.total() * (1 << n))
                assert q == Q(sum(mass * len(im) for im, mass in images.items()
                                  if y in im), images.total() * (1 << n))
                assert q <= p_star * (1 if y in base else Q(1, 1 << (n - d)))
                outside += (y not in base and q > 0)
                checks += 1
    assert outside
    print("two-list right sides", checks, "positive outside base image", outside)


def batch_moments():
    # A row shares Y among the different candidate vectors, with independent
    # target perturbations. Then enumerate all possible output columns in im W.
    d, n = 3, 5
    spaces = [s for k in range(d + 1) for s in subspaces(d, k)]
    base = image((1, 2, 4, 3, 5), d)

    @cache
    def law(vectors, s):
        counts = Counter()
        for y in range(1 << d):
            for c in product(s, repeat=len(vectors)):
                counts[tuple(dot(y, v ^ x) for v, x in zip(vectors, c))] += 1
        assert Q(max(counts.values()), counts.total()) <= Q(3, 4) ** len(vectors)
        return counts

    moments = rows = 0
    for k in range(1, 4):
        for vectors in combinations(range(1, 8), k):
            if len(span(vectors)) != 1 << k:
                continue
            for s in spaces:
                law(vectors, s)
                rows += 1
            for offset in range(0, len(spaces), 3):
                laws = [law(vectors, spaces[(offset + 3*j) % len(spaces)])
                        for j in range(n)]
                count = sum(prod(row[tuple((x >> j) & 1 for x in cols)]
                                 for j, row in enumerate(laws))
                            for cols in product(base, repeat=k))
                prob = Q(count, prod(row.total() for row in laws))
                assert 0 < prob <= Q(3, 4) ** ((n - d) * k)
                moments += 1
    print("shared row laws", rows, "joint image moments", moments)


def last_children():
    # d=3, n=4, t=u=1, G=1. Translate the first child of each path to
    # zero by absorbing it into the uniform prefix image. Enumerate the
    # resulting prefix images, last map, difference messages and all tests.
    n, d = 4, 3
    vals = range(1 << d)
    spaces = {l: subspaces(d, l) for l in (1, 2)}
    prefixes = list(product(vals, repeat=n))
    scores = []
    for rows in prefixes:
        null = {v for v in vals if all(not dot(v, x) for x in rows)}
        scores.append(tuple(sum(h <= null for h in spaces[l]) for l in (1, 2)))
    totals = [0, 0]
    squares = [0, 0]
    cases = 0
    choices = range(1 << n)
    kernel = Counter()
    for delta in choices:
        for i, j in product(choices, repeat=2):
            kernel[n - int(bool(delta & (i ^ j)))] += 1
        for last in vals:
            shifts = [sum(last << (j * d) for j in range(n) if (s & delta) >> j & 1)
                      for s in choices]
            for x in range(len(prefixes)):
                z1 = z2 = 0
                for shift in shifts:
                    a, b = scores[x ^ shift]
                    z1 += a
                    z2 += b
                totals[0] += z1
                totals[1] += z2
                squares[0] += z1 * z1
                squares[1] += z2 * z2
                cases += 1
    for j, l in enumerate((1, 2)):
        hs = spaces[l]
        intersection = Counter(len(a & b).bit_length() - 1
                               for a, b in product(hs, repeat=2))
        mean = Q(totals[j], cases)
        ratio = Q(squares[j] * cases, totals[j] ** 2)
        assert mean == Q(len(choices) * len(hs), 1 << (n * l))
        assert ratio == Q(sum(a * b * (1 << (k * i))
                              for k, a in intersection.items()
                              for i, b in kernel.items()),
                          intersection.total() * kernel.total())
        print("last-child forests", cases, "l", l, "mean", mean, "ratio", ratio)


def moment_bounds():
    tails = checks = 0
    for d in range(2, 6):
        for l in range(1, min(3, d) + 1):
            hs = subspaces(d, l)
            counts = Counter(len(hs[0] & h).bit_length() - 1 for h in hs)
            for j in range(1, l + 1):
                tail = Q(sum(c for k, c in counts.items() if k >= j), len(hs))
                assert tail <= Q(2) ** (-j * (d - 2*l + j) + j)
                tails += 1
    for t in (2, 4, 6, 8, 10):
        for u in range(1, 12):
            law = Counter({0: Q(1)})
            for n in range(1, t // 2 + 1):
                new = Counter()
                for r, mass in law.items():
                    stay = Q(1, 1 << u) + (1 - Q(1, 1 << u)) * Q(2) ** (r - t)
                    new[r] += mass * stay
                    new[r + 1] += mass * (1 - stay)
                law = new
                assert law.total() == 1
                for j in range(1, 3*t + 1):
                    val = sum(p * (1 << (j * (n - r))) for r, p in law.items())
                    p0 = Q(1, 1 << u) + Q(1, 1 << (t // 2))
                    assert val <= (1 + (1 << j) * p0) ** n
                    if j >= 2*t:
                        assert val <= 1 << (n*j - n*min(t, u) + n + 1)
                    checks += 1
    print("intersection tails", tails, "difference rank moments", checks)


if __name__ == "__main__":
    adaptive_blocks()
    two_lists()
    batch_moments()
    last_children()
    moment_bounds()
