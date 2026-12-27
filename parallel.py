"""Finite exact diagnostics for the Fourier step of parallel.md."""

from fractions import Fraction
from itertools import product


def dot(x, y):
    return (x & y).bit_count() & 1


def character(x, y):
    return 1-2*dot(x, y)


def spectrum(values):
    return [
        sum(character(i, x)*value for x, value in enumerate(values))
        for i in range(len(values))
    ]


def linearity(d):
    n = 1 << d
    for v in product((1, -1), repeat=n):
        w = spectrum(v)
        score = sum(v[x]*v[y]*v[x ^ y] for x in range(n) for y in range(n))
        assert n*score == sum(t**3 for t in w)
        assert score <= n*max(w)
    return 1 << n


def restriction(values, h):
    n = len(values)
    m = 1 << h
    w = spectrum(values)
    assert sum(t**4 for t in w) == n*sum(
        values[x]*values[y]*values[z]*values[x ^ y ^ z]
        for x, y, z in product(range(n), repeat=3)
    )
    total = 0
    collisions = 0
    deviations = 0
    for images in product(range(n), repeat=h):
        labels = [0]
        for a in images:
            labels += [x ^ a for x in labels]
        projected = [sum(dot(a, x) << j for j, a in enumerate(images)) for x in range(n)]
        collisions += projected[1] == projected[2]
        restricted = [values[x] for x in labels]
        u = spectrum(restricted)
        assert all(
            n*u[j] == m*sum(w[x] for x in range(n) if projected[x] == j)
            for j in range(m)
        )
        total += sum(t**4 for t in u)
        deviations += (n*sum(restricted)-m*sum(values))**2
    count = n**h
    assert collisions*m == count
    norm = max(map(abs, values))
    mean = Fraction(total, count*m**4)
    baseline = Fraction(sum(t**4 for t in w), n**4)
    assert mean <= baseline + Fraction(7*norm**4, m)
    if min(values) >= 0:
        assert deviations <= count*n*n*m*norm*norm
    return count, mean, baseline


if __name__ == '__main__':
    print("Linearity functions:", sum(linearity(d) for d in (1, 2, 3)))
    for f in [(1, 1, 0, 0, 1, 0, 2, 3), (0, 3, -1, 0, -2, 2, 1, -3)]:
        for h in (2, 3, 4):
            count, mean, base = restriction(f, h)
            print("h =", h, "maps =", count, "restricted fourth sum =", mean, "original =", base)
