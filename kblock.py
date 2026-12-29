"""Exact small checks for kblock.md, with Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")


def linear(columns, x):
    result = 0
    for j, column in enumerate(columns):
        if (x >> j) & 1:
            result ^= column
    return result


def scalar(a, b):
    return (a & b).bit_count() & 1


def image(columns):
    return frozenset(linear(columns, x) for x in range(1 << len(columns)))


def subspaces(d, t):
    vectors = range(1, 1 << d)
    return {space for columns in product(vectors, repeat=t)
            if len(space := image(columns)) == 1 << t}


def check_chunks():
    # Two local spaces of dimension two mapped to dimension three.
    count = 0
    maps = list(product(range(8), repeat=2))
    for u, v in product(maps, repeat=2):
        a, b = next((a, b) for a, b in product(range(4), repeat=2)
                    if (a or b) and linear(u, a) == linear(v, b))
        first = linear(u, a or 1)
        second = linear(v, b or 1)
        assert len(image((first, second))) <= 2
        count += 1
    print("disjoint-set dependence checks", count)


def check_auxiliary():
    n = 3
    labels = list(product((1, 2, 3), repeat=n))
    forms = list(product(range(4), repeat=n))
    masks = {}
    for words in labels:
        masks[words] = {i for i, f in enumerate(forms)
                        if all(scalar(a, b) == 0 for a, b in zip(words, f))}
    counts = Counter()
    for a, b in product(labels, repeat=2):
        v = sum(x != y for x, y in zip(a, b))
        assert Fraction(len(masks[a] & masks[b]), len(forms)) == Fraction(1, 2**(n+v))
        joint = Fraction(len(forms) - len(masks[a] | masks[b]), len(forms))
        alone = Fraction(len(forms) - len(masks[a]), len(forms))
        for size in (1, 3, 8):
            direct = joint**size / alone**(2*size)
            formula = ((1 - Fraction(2, 2**n) + Fraction(1, 2**(n+v)))
                       / (1 - Fraction(1, 2**n))**2)**size
            assert direct == formula
        counts[v] += 1
    print("auxiliary label pairs by distance", *[counts[v] for v in range(n+1)])


def check_kernels():
    # Rank two in the input, linear map between two 3-dimensional spaces.
    # Bit j of a mask means map j satisfies all annihilation equations.
    inputs = subspaces(3, 2)
    matrices = list(product(range(8), repeat=3))
    total = Counter()
    for t in (1, 2):
        kernels = subspaces(3, t)
        masks = {}
        for span, kernel in product(inputs, kernels):
            masks[span, kernel] = sum(
                1 << j for j, matrix in enumerate(matrices)
                if all(scalar(linear(matrix, x), z) == 0
                       for x in span for z in kernel))
            assert masks[span, kernel].bit_count() == len(matrices) >> (2*t)
        for (span, kernel), (other, second) in product(masks, repeat=2):
            overlap = len(span & other).bit_length() - 1
            common = len(kernel & second).bit_length() - 1
            both = (masks[span, kernel] & masks[other, second]).bit_count()
            assert Fraction(both, len(matrices)) == Fraction(2**(overlap*common), 2**(4*t))
            total[t] += 1
    print("joint kernel tests for dimensions 1 and 2", total[1], total[2])


def check_overlap_moments():
    # One site per block, g=2, p=4. After the first draw, a fresh
    # image lies in its span with probability at most 2^(-3).
    law = Counter()
    count = 0
    for u in product(range(16), repeat=2):
        for a, b in product(range(1, 4), repeat=2):
            w, x = linear(u, a), linear(u, b)
            count += 1
            if w and x:
                law[int(w == x)] += 1
    assert law == {0: 6*15*14, 1: 3*15*16+6*15}
    checks = 0
    for blocks in (1, 2, 3):
        for j in range(9):
            numerator = sum(2**(j*sum(pattern))*prod(law[k] for k in pattern)
                            for pattern in product(law, repeat=blocks))
            direct = Fraction(numerator, count**blocks)
            assert direct == Fraction(6*15*14+(3*15*16+6*15)*2**j, count)**blocks
            bound = (1 + Fraction(2**j, 2))**blocks * (1 + Fraction(2**j, 8))**(2*blocks)
            assert direct <= bound
            checks += 1
    print("map and label choices, overlap moments", count, checks)


def check_intersections():
    checks = 0
    for t in (1, 2):
        spaces = subspaces(6, t)
        histogram = Counter(len(a & b).bit_length()-1 for a, b in product(spaces, repeat=2))
        for blocks in (1, 2, 3):
            totals = Counter()
            for pattern in product(histogram, repeat=blocks):
                totals[sum(pattern)] += prod(histogram[j] for j in pattern)
            for j in range(1, blocks*t+1):
                direct = Fraction(totals[j], len(spaces)**(2*blocks))
                assert direct <= Fraction((t+1)**blocks, 2**(j*(6-2*t-1)))
                checks += 1
    print("subspace intersection tail bounds", checks)


def check_assignments():
    # Two external groups, with shared or independent forms at three targets.
    n = 3
    rhs = list(product(range(1 << n), repeat=2))
    labels = list(product(range(4), repeat=n))
    tests = nontrivial = 0
    for shared in range(4):
        forms = ((1, 1),)*shared + ((1, 2),)*(n-shared)
        assignments = [tuple(sum(scalar(forms[i][j], y[i]) << i for i in range(n))
                             for j in range(2)) for y in labels]
        assert len(set(assignments)) == len(assignments) >> shared
        for first, second in product(subspaces(3, 1), subspaces(3, 2)):
            spaces = (first, second)
            means = [Fraction(len(space), 1 << n) for space in spaces]
            law = Counter(tuple(a in space for a, space in zip(y, spaces)) for y in assignments)
            if not shared:
                for pattern in product((False, True), repeat=2):
                    probability = prod(p if ok else 1-p for p, ok in zip(means, pattern))
                    assert Fraction(law[pattern], len(labels)) == probability
            counts = [sum(all((c[j] ^ y[j]) not in spaces[j] for j in range(2))
                          for y in assignments) for c in rhs]
            direct = Fraction(len(rhs)*sum(v*v for v in counts), sum(counts)**2)
            formula = sum(freq*prod((1-2*p+p*ok)/(1-p)**2
                                    for p, ok in zip(means, pattern))
                          for pattern, freq in law.items()) / len(labels)
            assert direct == formula
            nontrivial += direct > 1
            tests += 1
    assert 0 < nontrivial < tests
    print("external second moments, including ratios above one", tests, nontrivial)


if __name__ == "__main__":
    check_chunks()
    check_auxiliary()
    check_kernels()
    check_overlap_moments()
    check_intersections()
    check_assignments()
