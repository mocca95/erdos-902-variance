"""Rational certificate for the successive signal tests in cascade.tex.

All entries in the tables are integers. No numerical optimizer is called.
Run channel.py separately for the binary coupling lemma.
"""
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import factorial
from certify import F, log_bounds, require

REF = [R(n, 1000) for n in (0, 1000, 2574, 5687, 11891, 24293)]
LAM = [0, 0, 0, R(34, 100), R(20, 100), R(13, 100)]
RATIO = [0, 0, 0, R(55, 1000), R(55, 100), R(423, 1000)]
# h, beta, eta, alpha, inside, v, outside, u, and four weighted scores
TESTS = [
    (1975955301,7991078,4710850,-6333305,-2093587,36661697,-1222140,183068345,-5834691,-25500328,-19978256,74460749),
    (1499810004,6091460,4446459,-3405228,-2157481,38361337,-776003,177836831,943872,-25036211,-26806548,69111554),
    (1726418532,1441590,549573,-1371982,-227209,6065264,-401311,127887444,1289096,-8920741,-6209417,25347986),
    (1320950401,1254056,469456,-1120058,-255401,6807035,-342486,135131023,3288151,-9013660,-8359510,26025372),
    (1580652573,296646,-73998,-294979,-23578,1256005,-110848,102053117,1721954,-3628892,-2233185,10785708),
    (1203467755,277954,-103768,-272261,-27832,1439217,-104425,111624229,2516081,-3749303,-2976345,11576304),
]
# Weights on budgets, then on tests in order.
DUAL = {
    3: (3474736,4274860,1511413,738989),
    4: (1856602,2446656,2742572,822359,379911,710908,1040988),
    5: (1207511,1592407,1875812,1988345,535577,246358,379117,759814,456452,958603),
}
TARGET = [R(n, 1000) for n in (0, 1000, 2562, 5682, 11898, 24316)]
L = log_bounds(R(2))[1]
HALF = R(1, 2)


def up(x):
    return R(-(-x * 10**16 // 1), 10**16)


@lru_cache(None)
def mg(p, t):
    """Upper bound on log(1+p*(exp(t)-1))-p*t."""
    require(0 < p < 1 and abs(t) <= 1)
    e = sum(t**k / factorial(k) for k in range(1, 11)) + 3*abs(t)**11/factorial(11)
    z = p*e
    require(z > -1)
    return up(sum((-1)**(k+1) * z**k / k for k in range(1, 8))-p*t)


def binary_kl(p, s):
    def log_up(x):
        return log_bounds(x)[1] if x >= 1 else -log_bounds(1/x)[0]
    return p*log_up(p/s)+(1-p)*log_up((1-p)/(1-s))


def ce(p, m):
    require(m >= 1)
    return log_bounds(1/p)[1]+(m-1)*log_bounds(1/(1-p))[1]


@lru_cache(None)
def flow(i):
    x, y = REF[i], REF[i-1]
    return 1/x, 1/(x-y)


@lru_cache(None)
def setup(j):
    i = j//2+3
    r, s = flow(i)
    l = LAM[i]
    delta = l*s*(1-s)
    cap = R(103, 100)*l*delta/8
    for p in (s-delta/2, s+delta/2):
        require(binary_kl(p, s) <= cap)
    row = tuple(R(n, 10**9) for n in TESTS[j])
    require(row[0] > 0 and row[5] >= 0 and row[7] > 0)
    return i, r, s, l, cap, row


def split(row):
    """Halve a cubic Bernstein curve with scalar coefficients."""
    a, b, c, d = row
    e, f, g = (a+b)/2, (b+c)/2, (c+d)/2
    h, k = (e+f)/2, (f+g)/2
    m = (h+k)/2
    return (a, e, h, m), (m, k, g, d)


def curves(j):
    i, r, s, l, cap, row = setup(j)
    h, beta, eta, alpha, inside, v, outside, u, *z = row
    d = REF[i-2]/REF[i-1]
    inner, outer, score = [], [], []
    for k in range(4):
        q, q2 = R(k, 3), R(k*(k-1), 6)
        c = u*mg(r, z[k]/u)
        inner.append(c + r*z[k] + alpha*(q-d) - v*(q2-2*d*q+d*d))
        outer.append(c - (s-r)*z[k] + beta*(q-HALF) - R(94,100)*l*l*s*(1-s)*(q-q2)/2)
        score.append(l*(q-HALF)-eta)

    def verify(left, right, depth):
        def bound(A, B, k, m):
            p, o, e, scores = A
            return o[k]+h*mg(s, -(e[k]+B[3][m])/h)
        gap = min(inside-max(left[0]+right[0]),
                  min(outside-(bound(left,right,k,m)+bound(right,left,m,k))/2
                      for k in range(4) for m in range(4)))
        if gap > 0:
            return 1, gap
        require(depth < 28)
        parts = [verify(right, piece, depth+1) for piece in zip(*map(split, left))]
        return sum(n for n, _ in parts), min(g for _, g in parts)
    data = tuple(map(tuple,(inner,outer,score,z)))
    return verify(data, data, 0)

def test_value(j, X, H, K, Z):
    i, r, s, l, cap, row = setup(j)
    h, beta, eta, alpha, inside, v, outside, u, *z = row
    x, y, t = X[i], X[i-1], X[i-2]
    w = x-y
    a, b = flow(i-1)
    d, ratio = 1-a/b, RATIO[i]
    j1 = ((1+ratio)*(cap*x+ce(a,y)-F(y,0))+(1+1/ratio)*H[i-1])/(2*b*b)
    g = (s-r)*Z-s*t+(r*x-s*w)/2
    return ((1+3*u)*K[i]+(h+R(8,100))*H[i]+(1+u)*(ce(r,x)-F(x,0))
            + Z*mg(r,l/2)+(x-Z)*mg(r,-l/2)-l*g
            - beta*(Z-t-w/2)+y*inside+w*outside+j1*v
            - alpha*(t-d*y)-eta*(1-s*w))


def budget(i, X, H, K):
    s = flow(i)[1]
    return L+ce(s,X[i]-X[i-1])-F(X[i],0)-H[i]-K[i+1]


def stage(n):
    w = [R(k, 10**7) for k in DUAL[n]]
    require(len(w)==n-1+2*(n-2) and min(w)>0)
    # The last lower bound follows from the preceding row by doubling.
    low = TARGET[:n]+[2*TARGET[n-1]+HALF]
    high = [0]+[(TARGET[n]+HALF)/2**(n-i)-HALF for i in range(1,n+1)]
    require(all(a < b for a,b in zip(low[1:],high[1:])))
    for i in range(2,n+1):
        require(low[i]-high[i-1] > 1)
    require(L < 1)
    # H_i,K_i are in [0,1] by the budget and cross-entropy bounds.
    # Maximize their linear contribution exactly.
    H, K = [R(0)]*7, [R(0)]*7
    idx = range(2*(n-2))
    for j in idx:
        i = setup(j)[0]
        require(test_value(j,low,H,K,0)>test_value(j,low,H,K,1))
    def total(X):
        vals = [budget(i,X,H,K) for i in range(2,n+1)]
        vals.extend(test_value(j,X,H,K,low[setup(j)[0]-1]) for j in idx)
        return sum(a*b for a,b in zip(w, vals))
    for vector, start in ((H, 2), (K, 3)):
        for i in range(start,n+1):
            baseline = total(low)
            vector[i] = R(1)
            if total(low) < baseline:
                vector[i] = R(0)
    for i in range(2,n+1):
        require(L+ce(flow(i)[1],high[i]-low[i-1])-F(low[i],0) < 1)
    values = [total([0]+list(corner)) for corner in product(*zip(low[1:],high[1:]))]
    margin = -max(values)
    require(margin > 0)
    print("stage", n, "corners", len(values), "margin >", int(margin*10**10), "/ 10^10")


if __name__ == "__main__":
    require(F(TARGET[2],0)-F(TARGET[2]-1,1)>L)
    for j in range(len(TESTS)):
        count, gap = curves(j)
        print("test", j+1, "pieces", count, "margin >", int(gap*10**12), "/ 10^12")
    for n in range(3,6):
        stage(n)
    require((TARGET[5]+HALF)/32 == R(7755,10000))
