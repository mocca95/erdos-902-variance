"""Finite exact checks for the stratified sampling formulas. Independent of asymptotics."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y)) / len(x)


def avg(x):
    return sum(x) / len(x)


def quad(rows, n):
    t = n
    ones = [Q(1)] * n
    h = [[Q(3, 5) if j % 3 == i else Q(0) for j in range(n)] for i in range(3)]
    masses = [Q(sum(z > 0 for z in v), n) for v in h]
    ks = [int(t * b / 2) for b in masses]
    residual = [1 - sum(Q(k, t) * v[j] / b for v, b, k in zip(h, masses, ks)) for j in range(n)]
    r = [x / avg(residual) for x in residual]
    laws = [[x / b + (1 - avg(v) / b) * y for x, y in zip(v, r)] for v, b in zip(h, masses)]
    for w in laws + [r]:
        assert avg(w) == 1 and min(w) >= 0
    assert [sum(k * w[j] for k, w in zip(ks, laws)) + (t - sum(ks)) * r[j]
            for j in range(n)] == [t * z for z in ones]
    for row in rows:
        lhs = sum(dot(row, v) ** 2 / b for v, b in zip(h, masses))
        rhs = Q(8, t) * (sum(k * dot(row, w) ** 2 for k, w in zip(ks, laws)) +
                         (t - sum(ks)) * dot(row, r) ** 2)
        assert lhs <= rhs


def rectangle(n):
    h = [[Q(1, n - i - j + 1) if i + j <= n else Q(0) for j in range(1, n)]
         for i in range(1, n)]
    harm = sum(Q(1, i) for i in range(1, n))
    for k in range(1, n):
        assert sum(v ** 2 for row in h[:k] for v in row[:n - k]) <= harm
    assert sum(map(sum, h)) == n * harm - (n - 1)


def varied():
    rng = Random(902)
    for _ in range(2500):
        m = rng.randrange(8, 41)
        row = [rng.choice((-1, 1)) for _ in range(m)]
        row[rng.randrange(m)] = 0
        groups = [rng.randrange(4) for _ in range(m)]
        hs = [[Q(rng.randint(1, 9), 10) if j == i else Q(0)
               for j in groups] for i in range(3) if i in groups]
        if not hs:
            hs = [[Q(1, 2)] * m]
        bs = [Q(sum(x > 0 for x in h), m) for h in hs]
        b = min(bs)
        t = -(-4 // b)
        ks = [int(t*mass/2) for mass in bs]
        z = [1-sum(Q(k, t)*h[j]/mass for k, h, mass in zip(ks, hs, bs))
             for j in range(m)]
        resid = [x/avg(z) for x in z]
        laws = [[x/mass+(1-avg(h)/mass)*v for x, v in zip(h, resid)]
                for h, mass in zip(hs, bs)]
        assert all(min(w) >= 0 and avg(w) == 1 for w in laws + [resid])
        for j in range(m):
            assert sum(k*w[j] for k, w in zip(ks, laws)) + (t-sum(ks))*resid[j] == t
        lhs = sum(dot(row, h)**2/mass for h, mass in zip(hs, bs))
        rhs = sum(k*dot(row, w)**2 for k, w in zip(ks, laws)) + (t-sum(ks))*dot(row, resid)**2
        assert t*lhs <= 8*rhs
        assert t*min(b, lhs) <= 8*min(1, rhs)


if __name__ == '__main__':
    quad(product((-1, 1), repeat=12), 12)
    print("4096 sign rows, unequal densities, exact slot identities and quadratic bounds")
    for n in range(2, 50):
        rectangle(n)
    print("48 triangular matrices, all crossing sums and total masses")
    varied()
    print('2500 varied instances with a zero diagonal, including truncation')
