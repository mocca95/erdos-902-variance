"""Independent numerical cross-check for tilt.tex, with Python 3.10+.

Run python3 checktilt.py [path/to/tiltdata.py]. The output can be
compared directly to tilt.txt. This uses only the integer parameters
from tiltdata.py. All calculations use 60-digit decimal arithmetic.
Use tilt.py for the exact rational certificate.

The channel calculation starts from the two conditional success
probabilities. The Bernstein calculations use the symmetric multi-affine
extension of each polynomial at the endpoints of each interval. The
final sum is separated by coordinate, so each endpoint can be maximized
independently.
"""
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys


getcontext().prec = 60
ZERO, ONE, HALF = D(0), D(1), D('0.5')
L = D(2).ln()


def check(condition):
    if not condition:
        raise ArithmeticError("Numerical cross-check failed")


def row(entries):
    return tuple(D(v) / 10**12 for v in entries)


def parameters():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 checktilt.py [path/to/tiltdata.py]")
    here = Path(__file__).resolve().parent
    if len(sys.argv) == 2:
        path = Path(sys.argv[1])
    else:
        path = here / 'tiltdata.py'
        if not path.is_file():
            path = here.parent / 'erdos-902' / 'tiltdata.py'
    data = run_path(str(path))
    return (row(data['REFERENCE']), row(data['TARGET']),
            tuple(map(row, data['TESTS'])),
            {n: row(w) for n, w in data['DUAL'].items()})


reference, target, tests, weights = parameters()


def rate(i):
    return 1 / reference[i]


def restricted(i):
    return 1 / (reference[i] - reference[i - 1])


@lru_cache(None)
def M(p, t):
    check(0 < p < 1 and abs(t) <= 2)
    return (1 - p + p * t.exp()).ln() - p * t


def F(x):
    return x * x.ln() - (x - 1) * (x - 1).ln()


def kl(x, y):
    return x * (x / y).ln() + (1 - x) * ((1 - x) / (1 - y)).ln()


def ce(x, size):
    # Affine extension, including size zero for the constant term.
    return -x.ln() - (size - 1) * (1 - x).ln()


@lru_cache(None)
def channel(s, lam, sigma, gamma, e, f, branch):
    delta = sigma * lam * s * (1 - s)
    g0, g1 = s - delta / 2, s + delta / 2
    check(0 < g0 < g1 < 1 and 2 * e >= 3 * abs(f) and gamma >= 0)

    @lru_cache(None)
    def score(v, q):
        # Conditional probabilities of I=1 at J=0 and J=1.
        x = v * g0 + branch * (1 - v)
        z = v * g1 + branch * (1 - v)
        p = x * (1 - q) + z * q
        cost = ZERO
        if v:
            cost = (z - x)**2 / 6 * sum(1 / t + 1 / (1 - t) for t in (x, p, z))
        goal = (e + f * (q - HALF)) * lam**2 * s * (1 - s) / 2
        return p, lam * (z - x) - cost - goal

    stack = [(ZERO, ZERO, ONE)]
    margins = []
    while stack:
        x, y, h = stack.pop()
        corners = [score(v, q) for v in (x, x + h) for q in (y, y + h)]
        probabilities, benefits = zip(*corners)
        gap = ZERO
        if not min(probabilities) <= s <= max(probabilities):
            gap = min(abs(p - s) for p in probabilities)
        distance = ZERO if y <= HALF <= y + h else min(abs(y - HALF), abs(y + h - HALF))
        margin = min(benefits) + 2 * gamma * gap**2 / (HALF**2 - distance**2)
        if margin <= 0:
            check(h > ONE / 2**22)
            stack.extend((v, q, h / 2) for v in (x, x + h / 2) for q in (y, y + h / 2))
        else:
            margins.append(margin)
    return len(margins), min(margins)


def cut(interval):
    a, b = interval
    mid = (a + b) / 2
    return ((a, mid), (mid, b))


def verify(j):
    i = 3 + j // 2
    lam, sigma, gamma, e, f, theta, h, beta, eta, alpha, inside, A, outside, u, B, mu, *z = tests[j]
    r, s = rate(i), restricted(i)
    a, b = rate(i - 1), restricted(i - 1)
    d = reference[i - 2] / reference[i - 1]
    k = len(z) - 1
    check(min(lam, sigma, h, A, u, B) > 0 and k in (3, 4))
    check(abs(d - (1 - a / b)) < D('1e-55'))

    @lru_cache(None)
    def blossom(x, y, inner):
        values = []
        for l in range(k + 1):
            t = [x] * (k - l) + [y] * l
            # The Bernstein basis weights become probabilities of counts
            # of independent bits with the individual means in t.
            probs = [ONE]
            for p in t:
                probs = [v * (1 - p) + w * p for v, w in zip(probs + [ZERO], [ZERO] + probs)]
            score = sum(c * zz for c, zz in zip(probs, z))
            cost = sum(c * M(r, zz / u) * u for c, zz in zip(probs, z))
            q = sum(t) / k
            # Products use distinct argument positions, averaged over
            # all ordered choices, even when endpoint values coincide.
            if inner:
                var = sum((v - d) * (w - d) for v, w in permutations(t, 2)) / (k * (k - 1))
                mq = sum((1 - v) * (w - d) for v, w in permutations(t, 2)) / (k * (k - 1))
                check(q < 1 or mq == 0)
                extra = B * (1 - q) * M(b, A * mu * mq / B / (1 - q)) if q < 1 else ZERO
                values.append(cost + r * score + alpha * (q - d)
                              + A * (M(a, mu * (d - q)) - b * mu * var) + extra)
            else:
                gain = sum(v * (1 - w) * (e + f * (p - HALF))
                           for v, w, p in permutations(t, 3)) / (k * (k - 1) * (k - 2))
                values.append((cost - (s - r) * score + beta * (q - HALF)
                               - lam**2 * s * (1 - s) * gain / 2, lam * (q - theta) - eta, score))
        return values

    stack = [(ZERO, ONE)]
    inner = []
    while stack:
        x = stack.pop()
        gap = inside - max(blossom(*x, True))
        if gap <= 0:
            check(x[1] - x[0] > ONE / 2**24)
            stack.extend(cut(x))
        else:
            inner.append(gap)

    stack = [((ZERO, ONE), (ZERO, ONE), 0)]
    outer = []
    while stack:
        x, y, depth = stack.pop()
        left = blossom(*x, False)
        right = blossom(*y, False)
        gap = outside - max((v + w + h * (M(s, -(ls + rz) / h) + M(s, -(rs + lz) / h))) / 2
                            for v, ls, lz in left for w, rs, rz in right)
        if gap <= 0:
            check(depth < 44)
            if depth % 2:
                stack.extend((x, piece, depth + 1) for piece in cut(y))
            else:
                stack.extend((piece, y, depth + 1) for piece in cut(x))
        else:
            outer.append(gap)

    counts, mins = zip(*(channel(s, lam, sigma, gamma, e, f, branch) for branch in range(2)))
    margin = min(*mins, min(inner), min(outer))
    print("test", j + 1, "pieces", *counts, len(inner), len(outer),
          "margin floor in 1e-14 units", int(10**14 * margin))


def stage(n):
    check(min(weights[n]) > 0 and len(weights[n]) == 3 * n - 5)
    mult = iter(weights[n])
    lo = target[:n] + (2 * target[n - 1] + HALF,)
    hi = (ZERO,) + tuple((target[n] + HALF) * 2**i / 2**n - HALF for i in range(1, n + 1))
    check(all(lo[i] < hi[i] for i in range(1, n + 1)))

    # Separate the weighted sum into its coefficients on H, K,
    # X, and -F(X), and its constant term.
    H, K = [ZERO] * (n + 2), [ZERO] * (n + 2)
    linear, penalty = [ZERO] * (n + 1), [ZERO] * (n + 1)
    rest = ZERO
    for i in range(2, n + 1):
        m = next(mult)
        s = restricted(i)
        check(lo[i] - hi[i - 1] > 1)
        check(L + ce(s, hi[i] - lo[i - 1]) - F(lo[i]) < 1)
        H[i] -= m
        K[i + 1] -= m
        penalty[i] += m
        linear[i] -= m * (1 - s).ln()
        linear[i - 1] += m * (1 - s).ln()
        rest += m * (L + ce(s, 0))

    for j in range(2 * (n - 2)):
        i = 3 + j // 2
        lam, sigma, gamma, e, f, theta, h, beta, eta, alpha, inside, A, outside, u, B, mu, *z = tests[j]
        m = next(mult)
        a, b, r, s = rate(i - 1), restricted(i - 1), rate(i), restricted(i)
        d = reference[i - 2] / reference[i - 1]
        delta = sigma * lam * s * (1 - s)
        g0, g1 = s - delta / 2, s + delta / 2
        gd = g0 * (1 - d) + g1 * d
        i0, i1, o0, o1 = kl(g0, gd), kl(g1, gd), kl(g0, s), kl(g1, s)
        zc = M(r, lam * (1 - theta)) - M(r, -lam * theta) - lam * (s - r) - beta + A * (o1 - o0)
        check(zc < 0)
        K[i] += (1 + (len(z) - 1) * u) * m
        H[i] += (h + gamma) * m
        H[i - 1] += B * m
        penalty[i] += m * (1 + u)
        penalty[i - 1] += m * A
        rest += m * (ce(r, 0) * (1 + u) + A * ce(a, 0) - eta + zc * target[i - 1])
        W = outside + beta / 2 + eta * s + lam * theta * s + A * o0
        linear[i] += m * (W + M(r, -lam * theta) - lam * theta * r - (1 + u) * (1 - r).ln())
        linear[i - 1] += m * (-W + inside + d * alpha + A * (i0 - (1 - a).ln()))
        linear[i - 2] += m * (lam * s + beta - alpha + A * (i1 - i0 + o0 - o1))

    check(min(penalty) >= 0)
    total = rest + sum(max(ZERO, v) for v in H[2:n + 1] + K[3:n + 1])
    for i in range(1, n + 1):
        total += max(linear[i] * x - (penalty[i] * F(x) if penalty[i] else ZERO)
                     for x in (lo[i], hi[i]))
    check(total < 0)
    print("stage", n, "corners", 2**n, "margin floor in 1e-10 units", int(-total * 10**10))


if __name__ == '__main__':
    check(target[1] == 1 and F(target[2]) - F(target[2] - 1) > L)
    check(len(tests) == 10 and (target[7] + HALF) / 128 == D('0.7766'))
    for j in range(len(tests)):
        verify(j)
    for n in range(3, 8):
        stage(n)
