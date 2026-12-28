"""Finite checks for the two samples and the avoidance estimate in spread.md."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run these checks without -O")


def paley(m):
    squares = {i * i % m for i in range(1, m)}
    out = [{(i + j) % m for j in squares} for i in range(m)]
    assert all((i in out[j]) + (j in out[i]) == 1
               for i, j in combinations(range(m), 2))
    return out


def fixed(out, d, u, v, p):
    """Choose v to realize the prescribed p if not supplied."""
    m = len(out)
    assert sum(p) == 1 and len(p) == len(u) == m
    a = [sum((p[j] for j in row), Q(0)) for row in out]
    if v is None:
        assert all((u[i] * a[i] > 0) == (p[i] > 0) for i in range(m))
        v = [p[i] / (u[i] * (2 * a[i]) ** d) if p[i] else Q(1)
             for i in range(m)]
    v0 = sum(v)
    raw = [v[i] * u[i] * (2 * a[i]) ** d for i in range(m)]
    z = sum(raw) / v0
    assert 0 < z <= 1
    assert raw == [v0 * z * pi for pi in p]
    assert 2 * sum(ai * pi for ai, pi in zip(a, p)) == 1 - sum(pi ** 2 for pi in p)
    return z, v


def checks(m, n):
    out = paley(m)
    vertices = set(range(m))
    def winners(targets):
        return {y for y in vertices if out[y].issuperset(targets)}
    assert all(winners(T) for T in combinations(vertices, n))
    p = [Q(2 * (i + 1), m * (m + 1)) for i in range(m)]
    z, v = fixed(out, n - 1, [1] * m, None, p)
    first, lists = Q(0), 0
    for targets in product(range(m), repeat=n - 1):
        R = winners(targets)
        assert len(R) >= n + 1
        prob = Q(1)
        for i in targets:
            prob *= p[i]
        first += prob * sum(v[i] for i in R)
        lists += 1
    assert first == sum(v) * z / (2 ** (n - 1))
    avoid, mixtures = 0, 0
    for prefix in combinations(vertices, n - 1):
        R = winners(prefix)
        for t in range(1, n):
            for h in range(t):
                for B in combinations(R, h):
                    queries = [set(B).union(S) for S in combinations(R.difference(B), t - h)]
                    w = [Q(sum(row.issuperset(U) for U in queries), len(queries))
                         for row in out]
                    for i, wi in enumerate(w):
                        r = len(R)
                        H = winners((*prefix, i))
                        k = len(H)
                        if set(B) <= out[i]:
                            assert not H.intersection(B)
                            assert wi <= Q(comb(r - h - k, t - h), len(queries))
                            if wi:
                                avg = r - h - Q(t - h - 1, 2)
                                assert wi <= (1 - k / avg) ** (t - h)
                        else:
                            assert not wi
                        avoid += 1
                    support = {i for i in vertices if w[i]}
                    # This property of the selected examples lets us choose q
                    # positive throughout the support. The theorem does not use it.
                    assert all(out[i].intersection(support) for i in support)
                    q = [Q(i + 1, sum(j + 1 for j in support)) if i in support else Q(0)
                         for i in range(m)]
                    scale = max(w)
                    d = n - t
                    z2, v2 = fixed(out, d, [wi / scale for wi in w], None, q)
                    # Directly average over both samples, grouping by the final list.
                    second = Q(0)
                    for suffix in product(support, repeat=d):
                        prob = Q(1)
                        for i in suffix:
                            prob *= q[i]
                        candidates = winners(suffix)
                        weight = sum(v2[y] * sum(out[y].issuperset(U) for U in queries)
                                     for y in candidates) / len(queries)
                        second += prob * weight
                    assert second == sum(v2) * scale * z2 / 2 ** d
                    mixtures += 1
    print(m, n, 'lists', lists, 'avoidance', avoid, 'mixtures', mixtures)


def scaled():
    checked = 0
    for n in range(8, 41):
        for t in range(8, n + 1):
            b = Q(t, n)
            for C in (Q(4, 5), Q(1), Q(3, 2), Q(2), Q(n)):
                k = C - b / 16
                for h in range(t):
                    z = Q(h, n)
                    x = 2 * C * (1 - z / b) + b / 16
                    if x < 1 or x - b + Q(1, n) <= k:
                        continue
                    avg = x - (b + z) / 2 + Q(1, 2 * n)
                    assert k < avg <= (1 - z / b) * (2 * C - 3 * b / 8)
                    assert (1 - k / avg) ** (t - h) <= (1 - k / (2 * C - 3 * b / 8)) ** t
                    assert k / (2 * C - 3 * b / 8) >= Q(1, 2) + b / (16 * C)
                    checked += 1
    print('scaled rational inequalities', checked)


if __name__ == '__main__':
    checks(7, 2)
    checks(19, 3)
    scaled()
