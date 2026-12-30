"""Exact checks for planted.md and numerical examples of its exponent."""

from itertools import combinations
from math import comb, log

if not __debug__:
    raise RuntimeError("Enable assertions")


def paley(q):
    squares = {i*i % q for i in range(1, q)}
    return [{(v+s) % q for s in squares} for v in range(q)]


def deletion():
    total = checks = 0
    for q, n in ((7, 2), (19, 3)):
        rows = paley(q)
        for T in combinations(range(q), n):
            assert any(row.issuperset(T) for row in rows)
            # Include threshold 1/2 or higher for extra finite tests.
            for r in range(1, n+1):
                small = sum(sum(x in rows[v] for v in T) < r for x in range(q))
                for j in range(1, n+1):
                    remaining = list(combinations(T, n-j))
                    common = [sum(row.issuperset(S) for row in rows) for S in remaining]
                    assert min(common) >= (n+1)*2**(j-1)
                    assert sum(common)*comb(n, r) <= len(remaining)*(
                        small*comb(n, r) + q*comb(j, r))
                    checks += 1
            total += 1
    print("Paley sets", total, "deletion bounds", checks)


def likelihoods():
    count = 0
    for n in range(2, 101):
        for r in range(1, (n+1)//2):
            R = {j: (1 << (n-j))*comb(j, r) for j in range(r, n+1)}
            assert R[n] == comb(n, r)
            for j in range(r, n):
                assert 2*(j+1-r)*R[j+1] == (j+1)*R[j]
                assert comb(j, r)*comb(n, j) == comb(n, r)*comb(n-r, n-j)
                if j > r:
                    assert R[j]**2 >= R[j-1]*R[j+1]
                count += 1
    print("ratio checks", count)


def twins():
    q, n = 19, 3
    rows = paley(q)
    # First copy has even indices. Use both choices of each within-pair game.
    checked = repeated = 0
    for flag in (0, 1):
        double = [{u for u in range(2*q) if u//2 in rows[x//2]
                   or (u == (x ^ 1) and x % 2 == flag)} for x in range(2*q)]
        for j in range(n+1):
            for T in combinations(range(2*q), j):
                J = {x//2 for x in T}
                repeated += len(J) < j
                for extra in range(q):
                    if len(J) == j:
                        break
                    J.add(extra)
                winners = [v for v in range(q) if rows[v].issuperset(J)]
                if j < n:
                    assert len(winners) >= (n+1)*2**(n-j-1)
                assert winners
                for v in winners:
                    for x in (2*v, 2*v+1):
                        assert x not in T and double[x].issuperset(T)
                        checked += 1
    print("twin winner checks", checked, "tests with repeated projections", repeated)


def entropy(x):
    return 0. if x in (0., 1.) else -x*log(x)-(1-x)*log(1-x)


def diagnostics():
    # Exploratory real-valued roots. The proof uses concavity.
    for a in (.1, .2, .25, .3, .35, .4, .45):
        lo, hi = a, 2*a
        for _ in range(55):
            b = (lo+hi)/2
            phi = (1-b)*log(2)+b*entropy(a/b)-entropy(a)
            if phi < 0:
                lo = b
            else:
                hi = b
        n = 1000
        r = round(n*a)
        crossing = next(j for j in range(r, n+1)
                        if (1 << (n-j))*comb(j, r) >= comb(n, r))
        print("alpha", a, "limiting exponent", round(hi, 6),
              "first j with R_j >= 1 at n=1000", crossing)


if __name__ == "__main__":
    deletion()
    likelihoods()
    twins()
    diagnostics()
