"""Exact finite checks of the prefix interpolation at p = r = 2.

Run python3 transfercheck.py alongside product.py (Python 3.10+).
"""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import combinations, product
from math import lcm, prod
from unittest.mock import patch

import product as data

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")


def examples():
    # Collect the inputs to product.system, including the restricted winner
    # laws constructed by product.winners. Skip the unrelated reverse tests.
    cases = []

    def collect(name, w, sets, q, t, th, cap=None, power=2):
        # Ignore the old noise parameter. Only the row data are reused.
        cases.append((name if power == 2 else "near-product", w, sets, q, t,
                      None if cap is None else cap[0], power))

    with patch.object(data, "system", collect), patch.object(data, "reverse_grid", lambda: None):
        with redirect_stdout(StringIO()):
            data.main()
    assert len(cases) == 8
    # A balanced example with nonuniform targets and zeros in the tilt.
    cases.append(("balanced tilt", (1, 2, 1, 2), [{0, 1}, {1, 2}, {2, 3}, {3, 0}],
                  [3, 1, 2, 4], 3, None, 2))
    # Distinct balanced rows, with P equal to two point masses and their mean.
    cases.append(("signed control", (1,)*4, [{0, 2}, {1, 3}, {0, 1}], [1]*3, 1,
                  [[1, 0, 0, 0], [0, 1, 0, 0], [1, 1, 0, 0]], 2))
    return cases


def noise(R):
    """Largest theta on the 1/10000 grid allowed by beta = 2/3."""
    assert R > 1

    def allowed(th):
        # Cube both sides of 3 + 2(R-1) - theta^2 (R-1)^2 >= 3 R^(2/3).
        return (3 + 2*(R-1) - th**2*(R-1)**2)**3 >= 27*R**2

    lo, hi = 0, 10000
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if allowed(F(mid, 10000)):
            lo = mid
        else:
            hi = mid
    assert allowed(F(lo, 10000)) and not allowed(F(hi, 10000))
    return F(lo, 10000)


def channel(mu, sets, a, th, erase):
    """Form the one-coordinate Gram matrix from output densities."""
    u = [[int(x in O)/b - 1 for x in range(len(mu))] for O, b in zip(sets, a)]
    alpha = th**2
    if erase:
        assert all(b == F(1, 2) for b in a)
        # First output is the erasure. Otherwise use (x, sign), with a fair
        # reference sign and the actual row sign under the channel.
        ref = [1-alpha] + [alpha*m/2 for m in mu for s in (-1, 1)]
        B = [[1] + [2*int(v == s) for v in row for s in (-1, 1)] for row in u]
    else:
        ref = mu
        B = [[1+th*v for v in row] for row in u]
    assert sum(ref) == 1 and all(min(row) >= 0 and data.dot(ref, row) == 1 for row in B)
    H = [[sum(m*v*w for m, v, w in zip(ref, y, z)) for z in B] for y in B]
    for y, row in enumerate(u):
        for z, col in enumerate(u):
            assert H[y][z] == 1 + alpha*sum(m*v*w for m, v, w in zip(mu, row, col))
    return H


def tests(n):
    if n <= 7:
        yield from (g for g in product(range(3 if n <= 4 else 2), repeat=n) if any(g))
    else:
        yield (1,)*n
        for i in range(n):
            yield tuple(int(j == i) for j in range(n))
            yield tuple((j+i) % n for j in range(n))
        for pair in combinations(range(n), 2):
            yield tuple(int(j in pair) for j in range(n))


def check(name, w, sets, weights, t, rows, power):
    n = len(sets)
    ys = range(n)
    mu = [F(v, sum(w)) for v in w]
    q = [F(v, sum(weights)) for v in weights]
    a = [sum(mu[x] for x in O) for O in sets]
    # The all-winning instance also admits c = 1/2, avoiding R = 1.
    R = 1/min(min(a), F(1, 2))
    th = noise(R)
    words = list(product(range(len(w)), repeat=t))
    mass = {x: prod(mu[j] for j in x) for x in words}
    if rows is None:
        # Reproduce the two tilts in product.system before normalizing.
        offset = 0 if power == 2 else 10000
        rows = [[mass[x]*(1 if t == 1 else offset + ((j+2*y) % 5)**2)
                 if sets[y].issuperset(x) else 0 for j, x in enumerate(words)] for y in ys]
    P = []
    mix = Counter()
    for y, row in enumerate(rows):
        total = sum(row)
        law = {x: F(v, total) for x, v in zip(words, row) if v}
        assert sum(law.values()) == 1 and min(law.values()) > 0
        assert all(sets[y].issuperset(x) for x in law)
        P.append(law)
        for x, v in law.items():
            mix[x] += q[y]*v
    K1 = max(v*a[y]**t/mass[x] for y in ys for x, v in P[y].items())
    K2 = max(v/mass[x] for x, v in mix.items())
    assert min(K1, K2) >= 1
    bound = K1**2*K2
    grams = []
    for i in range(t+1):
        # U_y = d_i^2 dQ_y^i/dmu^i. Store only prefixes with positive P mass.
        ref = {x: prod(mu[j] for j in x) for x in product(range(len(w)), repeat=i)}
        U = []
        for y in ys:
            marginal = Counter()
            for x, v in P[y].items():
                marginal[x[:i]] += v
            d = {x: v*a[y]**i/ref[x] for x, v in marginal.items()}
            assert max(d.values()) <= K1
            U.append({x: v**2/a[y]**i for x, v in d.items()})
        grams.append([[sum((ref[x]*u[x]*v[x] for x in u.keys() & v.keys()), F(0))
                       for v in U] for u in U])
    assert grams[0] == [[1]*n for _ in ys]
    balanced = all(b == F(1, 2) for b in a)
    gs = list(tests(n))
    for erase in range(1+balanced):
        H = channel(mu, sets, a, th, erase)
        # Integrate the independent suffix coordinates by their Gram entries.
        # Then g^T M_i g is exactly the squared L^2 norm of H_i.
        matrices = [[[q[y]*q[z]*G[y][z]*H[y][z]**(t-i) for z in ys] for y in ys]
                    for i, G in enumerate(grams)]
        for M in (matrices[0], matrices[-1]):
            data.psd([[bound*q[y]*(y == z)-M[y][z] for z in ys] for y in ys])
        for before, after in zip(matrices, matrices[1:]):
            delta = [[after[y][z]-before[y][z] for z in ys] for y in ys]
            if name == "signed control":
                # The last row/column has positive cross terms. Removing them
                # leaves a PSD matrix, so the step holds for every g >= 0.
                assert K1 == K2 == 2
                g = (-1, -1, 4)
                assert sum(g[y]*data.dot(before[y], g) for y in ys) >= F(4, 9)
                assert all(data.dot(row, g) == 0 for row in after)
                for y in (0, 1):
                    assert delta[y][2] > 0
                    delta[y][2] = delta[2][y] = F(0)
            data.psd(delta)
        D = lcm(*(v.denominator for M in matrices for row in M for v in row))
        scaled = [[[int(D*v) for v in row] for row in M] for M in matrices]
        for g in gs:
            norms = [sum(v*data.dot(row, g) for v, row in zip(g, M) if v) for M in scaled]
            assert all(b <= e for b, e in zip(norms, norms[1:])), (name, g, norms)
            assert norms[-1] <= D*bound*sum(m*v*v for m, v in zip(q, g))
    print(f"  {name}  t={t}  R={R}  theta={th}  K1={K1}  K2={K2}  "
          f"g={len(gs)}  erasure={'yes' if balanced else 'no'}")
    return len(gs), t, balanced


def main():
    print("Exact prefix checks for p=r=2, beta=2/3, alpha=theta^2")
    print("Each theta is the largest admissible multiple of 1/10000.")
    results = [check(*case) for case in examples()]
    for label, rows in [("Refresh", results), ("Erasure", [v for v in results if v[2]])]:
        print(f"{label}  systems={len(rows)}  weights={sum(v[0] for v in rows)}  "
              f"step comparisons={sum(k*t for k, t, _ in rows)}  "
              f"step certificates={sum(v[1] for v in rows)}  endpoint PSD tests={2*len(rows)}")
    print("PASS. On these instances every step holds for all nonnegative weights.")
    print("Both endpoint bounds hold for all real weights on these instances.")
    print("Signed control for both channels with g=(-1,-1,4) and t=1")
    print("  Squared norm drops from at least 4/9 to zero.")
    print("These checks imply no asymptotic conclusion or bound on f(n).")


if __name__ == "__main__":
    main()
