"""Finite checks for real.md and window.md. All tests are supplementary."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, log, sqrt
from random import Random


def nested(t):
    """Two conditional inclusion vectors for (8), when n-1 < sum(t) < n."""
    v = sum(t)
    n = int(v) + 1
    e = n - v
    assert 0 < e < 1
    left = e
    z = []
    for x in t:
        inc = min(1 - x, x * e / (1 - e), left)
        z.append(x + inc)
        left -= inc
    assert left == 0 and sum(z) == n
    lower = [(x - (1-e)*y)/e for x, y in zip(t, z)]
    assert sum(lower) == n-1
    for x, b, y in zip(t, lower, z):
        assert 0 <= b <= x <= y <= 1
        assert e*b + (1-e)*y == x
        assert e*(1-b) >= e*(1-x)
    return e, lower, z


def rounding():
    count = 0
    for t in product([F(i, 5) for i in range(6)], repeat=5):
        if sum(t).denominator != 1:
            nested(t)
            count += 1
    print('Nonintegral cube vectors, conditional rounding', count)


def probabilities():
    # Bound (4) at c = 49/100, using the elementary inequalities in the text.
    z = (F(2, 100) + F(2, 100)**2/2 + F(1, 100000))*F(499, 501)
    upper = F(51, 100)*(1-z+z*z/2)+F(1, 2)/(1-F(1, 100000))
    assert upper < 1
    print('Rational upper bound for (4)', upper)

    # Construct A and H by centering. Use nH throughout to stay integral.
    rng = Random(902009)
    n = 257
    A = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            A[i][j] = rng.choice((-1, 1))
            A[j][i] = -A[i][j]
    s = list(map(sum, zip(*A)))
    H = [[n*a-s[k]+s[j] for k, a in enumerate(row)] for j, row in enumerate(A)]
    assert all(H[i][j] == -H[j][i] for i in range(n) for j in range(n))
    assert all(sum(col) == 0 for col in zip(*H))
    # In (9), record the normalized improvement on type i and worst
    # loss on any other type under sigma_i in the ideal type matrix.
    hi, lo = [], []
    for i in range(n):
        indices = [j for j in range(n) if A[j][i] == 1]
        scores = [F(sum(H[j][k] for j in indices), n*len(indices)) for k in range(n)]
        hi.append(scores.pop(i))
        lo.append(min(scores))
    assert min(hi) > F(1,2) and min(lo) > -F(1,2)
    print('Centered type matrix', n, 'min own and min other', min(hi), min(lo))


def window():
    # For equal witnesses the relaxed overlap estimate differs by
    # n^(2n)/(n!)^2, so the two logarithms differ by approximately 2n.
    for n in (10, 100, 1000):
        exact = comb(n, n)**2 * factorial(n)
        ratio = F(n**(2*n), factorial(n) * exact)
        assert ratio > 1
        print('Log loss per row', n, round(log(ratio.numerator)/n-log(ratio.denominator)/n,6))
    L = log(2)
    C = sqrt(2)*L
    for n in (10**4, 10**6, 10**8):
        out = []
        for z in (-0.25, 0.25):
            lam = C*n**1.5 + n*(0.5*log(n)+1+log(C)-1.5*L+z)
            X = lam - n*(1+log(lam/n))
            m = int(X/(L*n))
            value = (m+1)*(X-L*n*m/2)
            assert abs(value - X*X/(2*L*n)-X/2) < L*n/8+1
            out.append(round((value+lam-L*n*n)/n**1.5, 6))
        print('Normalized (3)', n, *out)


if __name__ == '__main__':
    rounding()
    probabilities()
    window()
