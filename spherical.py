"""Finite checks for spherical.md. Run with Python 3.10+ and the standard library."""
from fractions import Fraction as Q
from itertools import product
from math import asin, exp, log, pi, sqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def pairs():
    ntests = 0
    for n in range(1, 21):
        for ell in range(n + 1):
            r = Q(ell, n)
            u = r*r
            assert 2*u/(1+u) <= r
            for j in range(1, 51):
                delta = Q(j, 100)
                y = 1-delta
                t = delta / (y*(1+u))
                v = u*delta/(1+u)
                assert t*y+y-1 == -v
                assert y**2 * ((1+t)**2-u*t*t) == (1-v)**2 * (1-u*delta**2/(1+u*y)**2)
                assert (v*v+u*delta**2/(1+u)**2)/2 == u*delta**2/(2*(1+u))
                ntests += 1
    print('Exact identities for joint Chernoff bound', ntests)

def orthants():
    # The exact trivariate formula follows by expanding the three signs.
    count = 0
    for i, j, k in product(range(-6, 7), repeat=3):
        a,b,c = i/200, j/200, k/200
        exact = log(1+(2/pi)*(asin(a)+asin(b)+asin(c)))
        approx = (2/pi)*(a+b+c)
        bound = 3*max(abs(a)+abs(b),abs(b)+abs(c),abs(c)+abs(a))**2
        assert abs(exact - approx) <= bound + 1e-14
        count += 1
    print('Trivariate orthant comparisons',count)

def threshold():
    print('s         a*          C(s)')
    L = log(2)
    for s in [0,0.25,0.5,1,2,4,8,16]:
        t = 2*s/pi
        a = L*t/(1+sqrt(1+L*t*t))
        assert abs(t*(L-a*a)-2*a) < 1e-12
        val = (L-a*a)*exp(t*a)
        grid = max((L-(x/10000)**2)*exp(t*x/10000) for x in range(8326))
        assert grid <= val + 1e-10
        assert val >= L and (s == 0 or val > L)
        print(f'{s:5.2f} {a:11.8f} {val:14.8f}')

if __name__ == '__main__':
    pairs()
    orthants()
    threshold()
