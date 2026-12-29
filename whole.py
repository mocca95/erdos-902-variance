"""Finite checks for the one-result-per-team construction, standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod


@lru_cache(None)
def log_bounds(x):
    """Enclose ln(x) by a positive series and a geometric tail."""
    x = F(x)
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    if x > 2:
        lo, hi = log_bounds(x/2)
        a, b = log_bounds(2)
        return lo+a, hi+b
    z = (x-1)/(x+1)
    lo = sum(2*z**k/k for k in range(1, 51, 2))
    return lo, lo + 2*z**51/(51*(1-z*z))


def binary_bounds(x):
    v = [a/b for a in log_bounds(x) for b in log_bounds(2)]
    return min(v), max(v)


def constants():
    lo, hi = binary_bounds(F(3, 2))
    l2, u2 = log_bounds(2)
    assert F(".58496") < lo < hi < F(".59")
    low, high = (1-hi**2)*l2, (1-lo**2)*u2
    assert F(".4559652969658") < low < high < F(".4559652969659")
    assert F(".75")*(1-3*F(".01")) > F(".59")+F(".03")
    # A specific choice bounding the limsup by .45597.
    a, alpha, beta = F(".58496"), F(".7499998"), F(1, 2**24)
    L = binary_bounds(2*alpha)[0]
    assert a < L and 4*(1-alpha)*(1-alpha*beta) > 1
    lam, c, rho, delta = (F(1, 10**i) for i in [8, 9, 12, 13])
    assert L*(1-2*lam)-a-lam > 2*lam*24
    assert 4*c < lam and 100*rho < c and 4*delta < rho
    assert rho < F(".03")*c and a+rho < 1
    w, p = F(".5")+F(1, 10**10), F(".5")-F(1, 10**24)
    assert -binary_bounds(2*(1-w))[0] < lam/4
    assert -binary_bounds(1-p)[1] > F(".99")
    assert log_bounds(2*p)[0] + delta*log_bounds(2*w)[0] > 0
    assert (1-a*a)*u2 < F(".45597")
    print("Rational comparisons passed. Rounded estimates")
    print("Dimension %.13g  threshold %.13g  sample %.13g" %
          (lo, low, (1-a*a)*u2))


def dot(v, z):
    return (v & z).bit_count() % 2


def sharing():
    # Four teams, two team reserves and one result per reserve and team.
    m = 4
    vectors = list(range(m))
    masks = range(2**m)
    total = 0
    for P in [(), (0,), (1,), (0, 1)]:
        for keep in masks:
            teams = [i for i in vectors if keep >> i & 1]
            for weights in [(1, 1, 1, 1), (2, 1, 2, 3), (2, 4, 8, 16)]:
                x = [weights[i] if i in teams else 0 for i in vectors]
                vals = []
                for A in product(masks, repeat=2):
                    surviving = [i for i in vectors if all(A[j] >> i & 1 for j in P)]
                    vals.append(sum(x[i] for i in surviving))
                u = F(1, 2**len(P))
                mean = F(sum(vals), len(vals))
                assert mean == u*sum(x)
                assert F(sum(v*v for v in vals), len(vals))-mean**2 == u*(1-u)*sum(v*v for v in x)
                total += 1
    profiles = 0
    for js in product(range(4), repeat=m):
        n = sum(js)
        s = sum(j > 0 for j in js)
        E = n-s
        successes = sum(all(j == 0 or t >> i & 1 for i, j in enumerate(js)) for t in masks)
        assert F(successes, len(masks)) == F(2**E, 2**n)
        assert js.count(1) >= n-2*E
        for z in range(1, m):
            # One distinct tag per listed player maximizes the ignored count.
            D = sum(j*dot(i, z) for i, j in enumerate(js))
            S = sum((j == 1)*dot(i, z) for i, j in enumerate(js))
            assert S >= D-2*E
        profiles += 1
    print("Retained-team mean and variance tests", total, "occupancy profiles", profiles)


def probe_weights():
    # Directly enumerate table assignments, then compare the contributions of
    # singleton teams to the truncated conditional probability of a second win.
    masses = (1, 3, 3, 1)
    checks = strict = 0
    for teams in [(0,), (1, 2), (1, 1), (1, 1, 2), (2, 3, 1), (3, 2, 1, 3)]:
        S = [t for t in teams if teams.count(t) == 1]
        for z in range(1, 4):
            for threshold in range(len(S)+2):
                count = loss = 0
                for tables in product(range(4), repeat=len(teams)):
                    if any(not t & 1 for t in tables):
                        continue
                    if sum(t == 1 and v in S for t, v in zip(tables, teams)) < threshold:
                        continue
                    mass = prod(masses[t] for t in tables)
                    blocked = {v for t, v in zip(tables, teams) if t == 1 and dot(v, z)}
                    if not blocked:
                        count += mass
                    elif not blocked.intersection(S):
                        loss += mass
                ideal = sum(3**len(A) for k in range(threshold, len(S)+1)
                            for A in combinations(S, k) if all(not dot(v, z) for v in A))
                W = F(ideal, 4**len(S))
                assert F(count+loss, 4**len(teams)) == W
                assert W <= F(1, 4**sum(dot(v, z) for v in S))
                strict += loss > 0
                checks += 1
    print("Singleton cutoffs", checks, "strict bounds ignoring repeated teams", strict)


def matrices():
    V = range(4)
    matrices = list(product(V, repeat=2))

    def apply(W, v):
        return dot(W[0], v) + 2*dot(W[1], v)

    def transpose(W):
        return tuple(dot(W[0], i)+2*dot(W[1], i) for i in (1, 2))

    tests = orbits = 0
    for guards in [(), (1,), (2,), (3,), (1, 2), (1, 1)]:
        eligible = [W for W in matrices if all(apply(W, u) == 0 for u in guards)]
        assert len(eligible) >= 2**(4-2*len(guards))
        for a, b in combinations([1, 2, 3], 2):
            assert len({(apply(W, a), apply(W, b)) for W in eligible}) == len(eligible)
            orbits += 1
        for W in eligible:
            T = transpose(W)
            for i, j, x, y in product(V, repeat=4):
                xx, yy = x ^ apply(T, i), y ^ apply(W, j)
                assert dot(j, x) ^ dot(i, y) == dot(j, xx) ^ dot(i, yy)
                assert all(dot(u, x) == dot(u, xx) for u in guards)
                tests += 1
    print("Translation and guard comparisons", tests, "free actions", orbits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    constants()
    sharing()
    probe_weights()
    matrices()
