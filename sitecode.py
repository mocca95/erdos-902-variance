"""Exact tests for the site-vector argument. Python 3.10+."""

from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


def span(vectors):
    s = {0}
    for v in vectors:
        s |= {u ^ v for u in s}
    return s


def rank(vectors):
    return len(span(vectors)).bit_length() - 1


def dot(x, y):
    return (x & y).bit_count() & 1


def linear(cols, v):
    result = 0
    for j, a in enumerate(cols):
        if (v >> j) & 1:
            result ^= a
    return result


def tensor(v, w, width):
    return sum(w << (i * width) for i in range(v.bit_length()) if (v >> i) & 1)


def product_codes():
    # Four sites in dimension two. The 81 ordered lists may repeat points.
    lists = list(product(range(1, 4), repeat=4))

    def generator(v):
        return [sum(dot(a, x) << j for j, x in enumerate(v)) for a in (1, 2)]

    codes = {v: generator(v) for v in lists}
    histogram = Counter()
    for v, w in product(lists, repeat=2):
        t = rank(tensor(x, y, 2) for x, y in zip(v, w))
        words = [a & b for a, b in product(codes[v], codes[w])]
        assert rank(words) == t
        histogram[t] += 1
    print("product ranks", sorted(histogram.items()), "lists of pairs", histogram.total())


def batch_defects():
    # Use exact kernel counts to verify all random-projection averages.
    for t in (1, 2, 3, 4):
        hist = Counter(t - rank(cols) for cols in product(range(1 << t), repeat=t))
        lost = sum(i * count for i, count in hist.items())
        null = sum(((1 << i) - 1) * count for i, count in hist.items())
        assert lost <= null < hist.total()
        assert null * (1 << t) == hist.total() * ((1 << t) - 1)
        print("batch dimension", t, "draws", hist.total(), "total defects", lost)


def evaluations():
    # Two independent batches in dimension two with one repeated vector.
    v = (1, 2, 3, 1)
    batches = ((0, 1), (2, 3))
    n = 3
    possible = list(product(range(1 << n), repeat=2))
    checks = strict = exact = drops = 0
    for normals in product(range(1, 1 << n), repeat=4):
        q = rank(tensor(x, y, n) for x, y in zip(v, normals))
        for proj in product(range(4), repeat=2):
            a = tuple(linear(proj, x) for x in v)
            projected = rank(tensor(x, y, n) for x, y in zip(a, normals))
            assert projected <= q
            drops += projected < q
            values = [tuple(linear(cols, x) for x in a) for cols in possible]
            valid = [ys for ys in values if all(dot(y, b) == 0
                                                for y, b in zip(ys, normals))]
            assert len(valid) == 1 << (2*n - projected)
            e = [rank(y[i] for y in valid) for i in range(4)]
            for batch in batches:
                loss = 2 - rank(a[i] for i in batch)
                defect = sum(n - e[i] for i in batch)
                assert defect <= projected + n * loss <= q + n * loss
                strict += defect < q + n * loss
                exact += defect == q + n * loss
                checks += 1
    assert min(strict, exact, drops) > 0
    print("batch inequalities", checks, "equalities", exact, "projection drops", drops)


def intersections():
    # Two projected label coordinates, four domains in dimension four.
    # Choose pairs of maps satisfying all conditions, then test every
    # row in a fixed three-dimensional local label image that kills them.
    n = 4
    a = (1, 2, 3, 1)
    examples = ((1, 2, 4, 8), (1, 1, 2, 2), (3, 3, 3, 3))
    local = (1, 2, 4)
    draws = compatible = checked = survivors = 0
    for normals in examples:
        maps = [cols for cols in product(range(16), repeat=2)
                if all(not dot(linear(cols, x), b) for x, b in zip(a, normals))]
        for first, second in combinations(maps, 2):
            draws += 1
            if any(rank((linear(first, x), linear(second, x))) != 2 for x in a):
                continue
            compatible += 1
            vectors = span(first + second)
            labels = [x for x in range(8) if all(not dot(linear(local, x), v)
                                                for v in vectors)]
            assert rank(labels) >= len(local) - rank(vectors)
            if len(labels) == 1:
                continue
            survivors += 1
            for b in normals:
                rows = [b] + [linear(local, x) for x in labels]
                assert n - rank(rows) >= 2
                checked += 1
    assert 0 < survivors < compatible < draws
    print("map pairs", draws, "independent at all sites", compatible,
          "nontrivial local choices", survivors, "restricted kernels", checked)


if __name__ == "__main__":
    product_codes()
    batch_defects()
    evaluations()
    intersections()
