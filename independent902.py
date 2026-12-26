"""Independent rational audit of the signal certificate in cascade.tex.

Run python3 independent902.py [path/to/cascade.py]. The only data read
from the project are the literal tables TESTS and DUAL. No project code
is imported. Each displayed margin is rounded down in units of 10^-12.
"""
import ast
from fractions import Fraction as R
from functools import lru_cache as memo
from itertools import product
from math import ceil, floor
from pathlib import Path
import sys


def check(ok):
    if not ok:
        raise ArithmeticError("Independent certificate failed")


path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("cascade.py")
tables = {
    node.targets[0].id: ast.literal_eval(node.value)
    for node in ast.parse(path.read_text(encoding="utf-8")).body
    if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
    and node.targets[0].id in ("TESTS", "DUAL")
}
tests = [[R(k, 10**9) for k in row] for row in tables["TESTS"]]
weights = {i: [R(k, 10**7) for k in row] for i, row in tables["DUAL"].items()}
check(len(tests) == 6 and all(len(row) == 12 for row in tests))

m = list(map(R, "0 1 2.574 5.687 11.891 24.293".split()))
target = list(map(R, "0 1 2.562 5.682 11.898 24.316".split()))
lam = list(map(R, "0 0 0 .34 .20 .13".split()))
xi = list(map(R, "0 0 0 .055 .55 .423".split()))
half = R(1, 2)
r = {i: 1/m[i] for i in range(2, 6)}
s = {i: 1/(m[i]-m[i-1]) for i in r}
d = {i: lam[i]*s[i]*(1-s[i]) for i in r}
cap = {i: R("1.03")*lam[i]*d[i]/8 for i in r}
D = 10**22


def up(t):
    return R(ceil(t*D), D)


def down(t):
    return R(floor(t*D), D)


@memo(None)
def log_bounds(y):
    check(y > 0)
    if y < 1:
        u, v = log_bounds(1/y)
        return -v, -u
    if y > 2:
        u, v = log_bounds(y/2)
        a, b = log_bounds(R(2))
        return a+u, b+v
    # 2 atanh(w) through degree 57. Since w <= 1/3, the tail is
    # at most 2*w^59/(1-w^2) <= 3*w^59.
    w = (y-1)/(y+1)
    b = R(0)
    for n in range(57, 0, -2):
        b = R(2, n) + w*w*b
    b *= w
    return down(b), up(b + 3*w**59)


@memo(None)
def M(p, t):
    check(0 < p < 1 and abs(t) < half)
    # Taylor polynomial of degree 18 for exp(t). The remainder is
    # bounded in absolute value by 2*(1/2)^19/19! < 10^-22.
    e = R(1)
    for n in range(18, 0, -1):
        e = 1 + e*t/n
    return up(log_bounds(1-p+p*(up(e)+R(1, D)))[1] - t*p)


def F(x, z=0):
    return x*log_bounds(x)[z] - (x-1)*log_bounds(x-1)[1-z]


def B(p, x):
    check(x >= 1)
    return -log_bounds(p)[0] - (x-1)*log_bounds(1-p)[0]


L = log_bounds(R(2))[1]


def channel(i, flip):
    """Complement both bits for branch two. Work in (u,g), with p=u*g."""
    center = 1-s[i] if flip else s[i]
    delta = d[i]
    x, z = center-delta/2, center+delta/2
    check(0 < x < center < z < 1)

    @memo(None)
    def obj(u, g):
        # The three nodes are u*x, u*g and u*z. Cancel a factor u.
        # The resulting lower bound is separately concave in u and g.
        cost = delta**2 * u * sum(1/(t*(1-u*t)) for t in (x, g, z))/6
        return lam[i]*delta*(u-R(".47")) - cost

    stack = [(R(0), R(1), x, z, 0)]
    count, worst = 0, R(100)
    while stack:
        a, b, j, k, depth = stack.pop()
        gap = max(a*j-center, center-b*k, 0)
        # delta^2 q(1-q) = delta^2/4 - (g-center)^2.
        denominator = (delta/2)**2 - max(0, j-center, center-k)**2
        check(denominator > 0)
        penalty = R(".16")*gap**2*delta**2/denominator
        lb = penalty + min(obj(u, g) for u, g in product((a, b), (j, k)))
        if lb > 0:
            count += 1
            worst = min(worst, lb)
        else:
            check(depth < 35)
            if (b-a)*delta*10 > k-j:
                mid = (a+b)/2
                stack.extend((lo, hi, j, k, depth+1) for lo, hi in ((a, mid), (mid, b)))
            else:
                mid = (j+k)/2
                stack.extend((a, b, lo, hi, depth+1) for lo, hi in ((j, mid), (mid, k)))
    print("channel", i, flip, "boxes", count, "margin", floor(worst*10**12))


def curves(j):
    i = 3 + j//2
    h, beta, eta, alpha, a0, v, b0, u, *z = tests[j]
    check(h > 0 and v >= 0 and u > 0)
    central = 1 - r[i-1]/s[i-1]

    @memo(None)
    def evalp(x):
        b = ((1-x)**3, 3*x*(1-x)**2, 3*x*x*(1-x), x**3)
        m0 = u*sum(w*M(r[i], val/u) for w, val in zip(b, z))
        z0 = sum(w*val for w, val in zip(b, z))
        A = m0 + r[i]*z0 + alpha*(x-central) - v*(x-central)**2
        B0 = m0 + (r[i]-s[i])*z0 + beta*(x-half) - R(".47")*lam[i]*d[i]*x*(1-x)
        return A, B0, lam[i]*(x-half)-eta, z0

    @memo(None)
    def local(a, b):
        # Recover cubic Bernstein coefficients by interpolation at the
        # endpoints and trisection points of each interval.
        def interp(f0, f1, f2, f3):
            p, q = (27*f1-8*f0-f3)/6, (27*f2-f0-8*f3)/6
            return f0, (2*p-q)/3, (2*q-p)/3, f3

        samples = [evalp(a+(b-a)*t/3) for t in range(4)]
        return tuple(zip(*(interp(*f) for f in zip(*samples))))

    def E(x, y):
        return x[1] + h*M(s[i], -(x[2]+y[3])/h)

    stack = [(R(0), R(1), R(0), R(1))]
    pieces, worst = 0, R(10)
    while stack:
        a, b, c, e = stack.pop()
        f, g = local(a, b), local(c, e)
        gap = min(a0 - max(point[0] for point in f+g),
                  b0 - max((E(x, y)+E(y, x))/2 for x, y in product(f, g)))
        if gap > 0:
            pieces += 1
            worst = min(worst, gap)
        else:
            check(b-a >= R(1, 1024))
            k, t = (a+b)/2, (c+e)/2
            stack.extend((ii, jj, kk, mm) for ii, jj in ((a, k), (k, b))
                         for kk, mm in ((c, t), (t, e)))
    print("curve", j+1, "boxes", pieces, "margin", floor(worst*10**12))


def dual(N):
    lows = {i: target[i] for i in range(1, N)}
    lows[N] = 2*target[N-1]+half
    highs = {i: (target[N]+half)/2**(N-i)-half for i in lows}
    check(all(lows[i] < highs[i] for i in lows))
    for i in range(2, N+1):
        check(lows[i]-highs[i-1] > 1)
        check(L+B(s[i], highs[i]-lows[i-1])-F(lows[i]) < 1)
    ws = weights[N]
    check(min(ws) > 0 and len(ws) == N-1+2*(N-2))

    @memo(None)
    def budget(i, x, y):
        return L + B(s[i], x-y) - F(x)

    @memo(None)
    def test(j, x, y, t, hprev, hcur, kcur):
        i = 3+j//2
        h, beta, eta, alpha, a0, v, b0, u, *z = tests[j]
        W = x-y
        Z = target[i-1]
        check(Z <= x)
        Dcur = B(r[i], x)-F(x)
        Dprev = B(r[i-1], y)-F(y)
        dist = ((Dprev+cap[i]*x)*(1+xi[i])+hprev*(1+1/xi[i]))/(2*s[i-1]**2)
        check(M(r[i], lam[i]/2)-M(r[i], -lam[i]/2)+lam[i]*(r[i]-s[i])-beta < 0)
        gain = lam[i]*((s[i]-r[i])*(Z-t-W*half)-r[i]*(t-y*half))
        prior = Z*M(r[i], lam[i]/2)+(x-Z)*M(r[i], -lam[i]/2)
        first = kcur + Dcur + R(".08")*hcur + prior - gain
        second = 3*u*kcur + u*Dcur
        inside = y*a0 - alpha*(t-(1-r[i-1]/s[i-1])*y) + v*dist
        outside = W*b0 - beta*(Z-t-W*half) + h*hcur - eta*(1-s[i]*W)
        return first + second + inside + outside

    # Enumerate the vertices for all entropy and size variables jointly.
    count, worst = 0, None
    for sizes in product(*[(lows[i], highs[i]) for i in lows]):
        X = (None,) + sizes
        for bits in product((0, 1), repeat=2*N-3):
            H = (0, 0) + bits[:N-1]
            K = (0, 0, 0) + bits[N-1:] + (0,)
            values = [budget(i, X[i], X[i-1])-H[i]-K[i+1] for i in range(2, N+1)]
            for i in range(3, N+1):
                for j in (2*i-6, 2*i-5):
                    values.append(test(j, X[i], X[i-1], X[i-2], H[i-1], H[i], K[i]))
            check(len(values) == len(ws))
            candidate = sum(a*b for a, b in zip(ws, values))
            if worst is None or candidate > worst:
                worst = candidate
            count += 1
    check(count == 2**(3*N-3) and worst < 0)
    print("dual", N, "corners", count, "margin", floor(-worst*10**12))


if __name__ == "__main__":
    print("All margins are lower bounds in units of 10^-12.")
    gap = F(target[2])-F(target[2]-1, 1)-L
    check(gap > 0)
    print("base margin", floor(gap*10**12))
    for i in range(3, 6):
        for t in (s[i]-d[i]/2, s[i]+d[i]/2):
            gap = cap[i]-t*log_bounds(t/s[i])[1]-(1-t)*log_bounds((1-t)/(1-s[i]))[1]
            check(gap > 0)
            print("capacity", i, "margin", floor(gap*10**12))
        for flip in (0, 1):
            channel(i, flip)
    for j in range(6):
        curves(j)
    for N in range(3, 6):
        dual(N)
    check((target[5]+half)/32 == R(".7755"))
    print("Lower bound 0.7755")
