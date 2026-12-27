"""Rational comparisons for escape in two steps. Run positive.py for the root bracket."""
from fractions import Fraction as R
from math import comb
from certify import require

lo, hi = R("2.562183"), R("2.562184")
t = R(".589")
d0, d1 = 1/hi, 1/lo
s, alpha = 1-d0, 1-d0-t*(1/(hi-1)-d1)
c, u = R(".54"), R(".0048")
require(1 - d1 - t*(1/(lo-1) - d0) > 0)
require(0 < d0 < d1 < R(".5") and 0 < alpha < s < 1)
for r, h in enumerate([0, 0, 1, 1, 2, 2, 3, 3, 3, 4, 4]):
    # E[(Bin(r,d)-h)_+] + (h-rd)d is nonnegative by the independent coupling.
    tail = sum((k-h)*comb(r,k)*d1**k*s**(r-k) for k in range(h+1, r+1))
    top = tail + h*d1 - r*d0*d0
    require(top >= 0)
    upper = top / (d0*(1-d1))
    gap = 1 + u*(s**(-r)-1) - alpha**r - c*upper
    require(gap >= 0 if r == 0 else gap > R(".0005"))
    print("r", r, "margin floor in millionths", int(10**6*gap))
gap = 1 + u*(s**(-11) - 1) - alpha**11
require(gap >= 0 and gap**2 >= c*c*11)
require(u*s**(-11)*(1/s-1) > R(".4"))
require(c*c < 44*R(".09")**2)
bound = (1-t)*d1 + (hi-1)*(1-c-u) + 10*hi*u
require(bound < R(".995"))
print("Inequality (9) checked also at 11 and by increments thereafter")
print("Final upper bound in millionths, rounded up", -((-10**6*bound)//1))
alternate = (1-t)*d1 + (hi-1)*(1-c-u) + (29-lo)*u
require(alternate < R(".999"))
print("Ground set 29n bound in millionths, rounded up", -((-10**6*alternate)//1))
