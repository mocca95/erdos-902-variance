"""Finite checks for the five-element projection tables. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb

Q = 5
A = F(69255, 100000)
C = F(54998, 100000)
ALPHA = F(80815, 100000)
BETA = F(4512, 10000)
ORTH = F(20001, 100000)
P = F(4999999, 10000000)
WEIGHTS = [F(x, 1000) for x in (30, 38, 432, 432, 38, 30)]
WIN = [sum(w * F(comb(i, k), comb(Q, k)) for i, w in enumerate(WEIGHTS))
       for k in range(Q+1)]


@lru_cache(None)
def log_bounds(x):
    """Enclose ln(x) by the odd-power expansion in (x-1)/(x+1)."""
    x = F(x)
    assert x > 0
    z = (x - 1) / (x + 1)
    terms = 80
    value = sum(2 * z ** (2*i+1) / (2*i+1) for i in range(terms))
    error = 2 * abs(z) ** (2*terms+1) / ((2*terms+1) * (1 - z*z))
    return value-error, value+error


def constants():
    low2, high2 = log_bounds(2)
    assert 0 < low2 < high2 < log_bounds(Q)[0]
    assert ORTH > F(1, Q)
    threshold = high2 - A*A*low2**2/log_bounds(Q)[1]
    assert threshold < C < F(55, 100)
    L_low = log_bounds(2*ALPHA)[0] / high2
    L_high = log_bounds(2*ALPHA)[1] / low2
    kappa_high = -log_bounds(F(98, 100))[0] / low2
    j_low = -log_bounds(1-P)[1] / high2
    rev_h = 1 + (ORTH*log_bounds(1-ALPHA)[0]
                 + (1-ORTH)*log_bounds(1-ALPHA*BETA)[0]) / low2
    rev_g = log_bounds(2*(1-P))[0] / high2
    guards = log_bounds(2*P)[0] + log_bounds(F(102, 100))[0]/10000
    rate = F(69269, 100000)
    small = rate * (1-F(1, 10000)) - F(75, 100)/20000
    assert F(7, 10) > L_high >= L_low > rate
    assert 0 < kappa_high < F(3, 100)
    assert L_high + kappa_high < F(75, 100) < F(99, 100) < j_low
    assert rev_h > F(1, 10000)
    assert rev_g > F(2, 10000000)
    assert guards > 0 and small > A
    print("Rational comparisons passed. Rounded estimates")
    print("L %.10f  kappa %.10f  J %.10f" % (L_low, kappa_high, j_low))
    print("Reverse gains H %.10f  G %.10f  guard rate (nats) %.10f" %
          (rev_h, rev_g, guards))
    print("Small-list rate %.10f  threshold %.10f" % (small, threshold))


def tables():
    assert sum(WEIGHTS) == 1 and WEIGHTS == WEIGHTS[::-1]
    assert WIN == [F(x, 10000) for x in (10000, 5000, 2256, 884, 376, 300)]
    ratios = []
    for k in range(1, Q+1):
        assert WIN[k]**4 * 2**(5*k-1) >= 1
        rho = WIN[k+1]/WIN[k] if k < Q else F(1)
        assert rho**10 <= BETA**10 * 2**(3*(k-1))
        ratios.append(rho)
    print("Win probabilities", *WIN[1:])
    print("Conditional bounds", *ratios)
    weight = [WEIGHTS[t.bit_count()]/comb(Q, t.bit_count()) for t in range(1<<Q)]
    tests = 0
    for target in range(1, 1<<Q):
        k = target.bit_count()
        for shift in range(1, Q):
            moved = ((target << shift) | (target >> (Q-shift))) & ((1<<Q)-1)
            for needed in (target, target | moved):
                pos = sum(w for t, w in enumerate(weight) if t & needed == needed)
                neg = sum(w for t, w in enumerate(weight) if not t & needed)
                assert pos == neg == WIN[needed.bit_count()]
                if needed == target | moved:
                    assert pos <= WIN[k]*ratios[k-1]
                tests += 1
    print("Table and shift cases, each checked for both winners", tests)


V = list(product(range(Q), repeat=2))


def dot(x, y):
    return (x[0]*y[0]+x[1]*y[1]) % Q


def collisions():
    # Up to translation it suffices to include the origin. For each of the
    # nonzero projective directions, group the four proportional forms.
    directions = [(1, i) for i in range(Q)] + [(0, 1)]
    mask = [[1 | (1 << dot(i, y)) for y in V] for i in directions]
    tests = 0
    for size in range(1, Q+1):
        for tail in combinations(range(1, len(V)), size-1):
            prob = WIN[1]
            for row in mask:
                cover = 1
                for index in tail:
                    cover |= row[index]
                prob *= WIN[cover.bit_count()]**(Q-1)
            assert prob * 2**(size*len(V)) >= 1
            tests += 1
    print("Projection lists through zero checked by exact products", tests)


def moments():
    # A tag with distinct target projections, one first reserve and one
    # guard. The two tables of five bits have different probability laws.
    guard_weights = [(1-P)**k * P**(Q-k) for k in range(Q+1)]
    main_weights = [w/comb(Q, k) for k, w in enumerate(WEIGHTS)]
    e1, e2 = (1, 0), (0, 1)
    cases = [
        ([0], e1, e1, ALPHA),
        ([0, 2], e1, e2, ALPHA*BETA),
        ([0, 1, 2], e1, (3, 2), ALPHA),
        ([0, 1, 2, 4], e2, e2, ALPHA*BETA),
        (list(range(Q)), e2, e1, ALPHA),
    ]
    for vals, j, u, prob_h in cases:
        req = [sum(1 << ((dot(j, x)-v) % Q) for v in vals) for x in V]
        guard = [1 << dot(u, x) for x in V]
        stats = [[[0, 0, 0] for _ in range(Q+1)] for _ in range(Q+1)]
        for main in range(1 << Q):
            hits = [g for b, g in zip(req, guard) if b & main == b]
            for gm in range(1 << Q):
                n = sum(bool(g & gm) for g in hits)
                t = stats[main.bit_count()][gm.bit_count()]
                t[0] += n
                t[1] += n*n
                t[2] += bool(n)
        ex, ex2, positive = [
            (1-prob_h)*sum(t[k]*w*m for row, m in zip(stats, main_weights)
                           for t, w in zip(row, guard_weights))
            for k in range(3)
        ]
        pair_sum = F(0)
        bound = F(0)
        for z, req_z in zip(V[1:], req[1:]):
            cost = 1-P if dot(u, z) else F(1)
            pair_sum += cost * WIN[(req_z | req[0]).bit_count()] / WIN[len(vals)]
            rho = WIN[len(vals)+1]/WIN[len(vals)] if len(vals) < Q else F(1)
            bound += cost * (rho if dot(j, z) else 1)
        assert ex == len(V)*(1-prob_h)*(1-P)*WIN[len(vals)]
        assert ex2 == ex*(1+pair_sum)
        assert pair_sum <= bound
        assert positive >= ex*ex/ex2 >= ex/(1+bound)
    print("Tag experiments", len(cases), "main and guard tables",
          len(cases)*2**(2*Q))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    constants()
    tables()
    collisions()
    moments()
