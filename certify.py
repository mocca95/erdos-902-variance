"""Exact numerical inequalities for the two-copy bound. Python 3.10+."""
from fractions import Fraction as R
from functools import lru_cache
from math import isqrt

ROW = tuple(map(R, ("0", "1", "2.562183", "5.66995", "11.85091", "24.2118", "48.9261", "98.3544")))
DEN = 10**20
N = 512


def require(b):
    if not b:
        raise ArithmeticError("Certificate failed")


def sqrt_up(q):
    require(q >= 0)
    return R(isqrt((q * DEN**2).__floor__()) + 1, DEN)


@lru_cache(None)
def log_unit(t):
    # For 1 <= t <= 2 the error is at most 2 z^49 / (49(1-z^2)).
    require(1 <= t <= 2)
    z = (t - 1) / (t + 1)
    lo = 2 * sum(z**i / i for i in range(1, 49, 2))
    return lo, lo + 2 * z**49 / (49 * (1 - z*z))


@lru_cache(None)
def log_bounds(t):
    require(t >= 1)
    k = 0
    while t > 2:
        t /= 2
        k += 1
    a, b = log_unit(R(2))
    l, h = log_unit(t)
    return R((l + k*a) * DEN // 1, DEN), R(-(-(h + k*b) * DEN // 1), DEN)


def F(t, upper):
    require(t > 1)
    if t < 2:
        return t * log_bounds(t)[upper] + (t-1) * log_bounds(1/(t-1))[upper]
    return t * log_bounds(t)[upper] - (t-1) * log_bounds(t-1)[1-upper]


def E(t):
    return (t-1) / (2*t)


def certify():
    L = log_bounds(R(2))[1]
    for i in range(2, len(ROW)):
        x, b, c = ROW[i], ROW[i-1], ROW[i-2]
        if i % 2 == 0:
            gap = F(x, 0) - F(x-b, 1) - L
            require(gap > 0)
            print("Row", i, "ordinary margin >", int(gap * 10**10), "/ 10^10")
            continue
        top = b + 1/(35*b)
        require(2*b + R(1, 2) < x and b*b > c*x and b > 2*c)
        require(x-top > 2 and F(x, 0)-F(x-top, 1) > L)
        margins = []
        for j in range(N):
            l = b + (top-b)*j/N
            h = b + (top-b)*(j+1)/N
            a = L - F(h, 0) + F(h-c, 1)
            d = L - F(x, 0) + F(x-l, 1)
            if a < 0 or d < 0:
                continue
            w = x-l
            v = 2*b + R(1, 2)-h
            require(v > 1 and E(x)*v*v > 4*h*h*a)
            p = c*(l-c)/l - (h-c)**2 * a/2
            q = p - x*((sqrt_up(R(2))-1)*sqrt_up(E(x)*a)+sqrt_up(E(w)*d)/4)
            require(0 < q < h/4)
            r = w/8 - w*q/(2*h)
            require(x*x*w*w*d <= 16*l*l*r)
            gap = (b*l/x-c)/w - sqrt_up(E(x)*a) - sqrt_up(r*d)
            require(gap > 0)
            margins.append(gap)
        print("Row", i, len(margins), "intervals retained of", N,
              "margin >", int(min(margins) * 10**10), "/ 10^10")
    result = (ROW[-1] + R(1, 2)) / 2**(len(ROW)-1)
    require(result == R(7723, 10000))
    print("Lower bound", result, "= 0.7723")


def ceiling():
    # Initial rows of the obstruction to iterating the scalar inequalities.
    profile = [R(0), R(1), R("2.576")] + [
        R(31,40)*2**i - R(1,2) - R(1,8*2**i) for i in (3,4)]
    for i in (3,4):
        x,y,t = profile[i],profile[i-1],profile[i-2]
        a = log_bounds(R(2))[0] - F(y,1) + F(y-t,0)
        g = (y*y/x-t)/(x-y)
        require(0 < g and g*g < E(x)*a)
        print("Profile row", i, "squared margin >", int((E(x)*a-g*g)*10**10), "/ 10^10")


if __name__ == "__main__":
    certify()
    ceiling()
