"""Finite rational checks of phase.md. No asymptotic claims depend on them."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run phase.py with assertions enabled")


def dot(p, v):
    return sum(a*b for a, b in zip(p, v))


def triangular(S, mu, nu, f):
    cols = range(len(nu))
    K = [[sum(p*r[i]*r[j] for p, r in zip(mu, S)) for j in cols] for i in cols]
    total = 0
    before = []
    for z in sorted(cols, key=lambda i: abs(f[i])):
        g = sum(nu[j]*K[z][j]*f[j] for j in before)
        g += nu[z]*K[z][z]*f[z]/2
        total += nu[z]*f[z]*g
        before.append(z)
    assert 2*total == dot(mu, [dot(nu, [x*y for x,y in zip(r, f)])**2 for r in S])


def mult(vals):
    a, b = 1, 0
    for x, y in vals:
        a, b = a*x - b*y, a*y + b*x
    return a, b


def mean(p, vals):
    return tuple(dot(p, col) for col in zip(*vals))


def complex_test(S, t, z):
    mu = (Q(1,7), Q(2,7), Q(4,7))
    nu = (Q(1,6), Q(1,6), Q(1,3), Q(1,3))
    phase = [((1-j*j)/(1+j*j), 2*j/(1+j*j))
             for j in (Q(1,25), Q(-1,25), Q(1,19), Q(-1,19))]
    # e=1/4, h=4 sqrt(t) Im phase. Opposite signs on equal-mass pairs.
    assert mean(nu, phase)[1] == 0 and all(x*x+y*y == 1 for x,y in phase)
    assert 16*t*dot(nu, [y*y for _, y in phase]) <= 1
    W = [[1+x for x in r] for r in S]
    a = dot(mu, [r[z] for r in S])
    # L=t+2. The last length is automatic by nonnegativity.
    d = max(Q(1,t+2), *(dot(nu, r) for r in S))
    for s in range(1, t+2):
        for js in combinations_with_replacement(range(4), s):
            F = dot(mu, [prod(r[j] for j in js) for r in W])
            d = max(d, (1-F)/s)
    weights, terms, masses = [], [], []
    for ys in product(range(4), repeat=t):
        m = dot(mu, [r[z]*prod(r[j] for j in ys) for r in W])
        assert m >= 1-(t+1)*d
        weights.append(prod(nu[j] for j in ys))
        masses.append(m)
        terms.append(tuple(m*v for v in mult(phase[j] for j in ys)))
    direct = mean(weights, terms)
    from_rows = []
    for r in W:
        u = mean(nu, [(x*v, y*v) for v,(x,y) in zip(r, phase)])
        from_rows.append(tuple(r[z]*p for p in mult([u]*t)))
    assert direct == mean(mu, from_rows)
    # Test the local calculation in (3) separately. It only uses the row
    # upper bound and the lower bound for lists starting with z of length t+1.
    if d*t <= 1:
        floor = 1-(t+1)*d
        assert abs(direct[1]) <= dot(weights, masses)-floor <= max(a, 0)+6*t*d
        return 1, int(floor > 0)
    return 0, 0


def main():
    mu = (Q(3,5), Q(2,5))
    nu = (Q(1,7), Q(2,7), Q(4,7))
    count = 0
    for v in product((-1, 0, 1), repeat=6):
        for f in [(1,-1,2), (Q(2,3), Q(1,3), Q(-1,3)), (-1,0,1)]:
            triangular([v[:3], v[3:]], mu, nu, f)
            count += 1
    print("weighted triangular identities", count)
    rng = Random(902)
    tested = bounded = positive = 0
    for _ in range(40):
        S = [[Q(rng.randint(-5,5),5) for _ in range(4)] for _ in range(3)]
        for t in (1,2,3):
            for z in range(4):
                ok, pos = complex_test(S, t, z)
                bounded += ok
                positive += pos
                tested += 1
    print("complex product identities", tested)
    print("including checks of (3) with td <= 1", bounded)
    print("of which the subtracted lower bound is positive", positive)
    assert positive
    e = Q(1,80)
    exact = 25/(e*(1-e*e)/2 - 20*e*e)
    assert exact == Q(25600000,3199) < 8192
    print("final constant before rounding", exact)


if __name__ == "__main__":
    main()
