"""Rational comparisons for mixed.md and finite examples for prefixes.md.

Run with Python 3.10+ next to private.py. No external dependencies.
"""
from fractions import Fraction as R
from math import comb
from private import L, H, F, drop, xlogx, interval_sum, scale, above, below


def logs(x):
    return scale(1/x,xlogx(x))


def rate(j,x,y,v):
    # j iid uniform sets of size y*n, other tests fair, block of x*n rows.
    value=(1+v)**j-R(2)**(j-3)*v**j
    return interval_sum(scale(j,H(x,y)),scale(j*y,logs(v)),scale(-x,logs(value)))


def mixed():
    a,b=R("2.562"),R("2.563")
    c,w=R("12.25"),R("5.865")
    above(interval_sum(drop(a,1),scale(-1,L)),0)
    below(interval_sum(drop(b,1),scale(-1,L)),0)
    below(F(R("1.2")),L[0])
    above(F(R("1.4")),L[1])
    print("Root intervals verified")
    tests=[
        (interval_sum(L,scale(-1,drop(c,w))),R(".0007")),
        (scale(w,logs(R(4,3))),L[1]),
        (rate(2,c,w,R(5,4)),R("1.76")),
        (rate(3,c,w,R(7,5)),R("1.897")),
        (rate(3,a,R(1),R(4,5)),R(".189")),
        (rate(3,b,R(1),R(4,5)),R(".189")),
        ((R("1.76"),)*2,2*L[1]),
        ((R("2.086"),)*2,3*L[1]),
    ]
    for j,(value,threshold) in enumerate(tests):
        if not all(isinstance(z,R) for z in value):
            raise ArithmeticError("inexact interval")
        above(value,threshold)
        print("Comparison",j+1,"margin floor in 1e-8 units",int((value[0]-threshold)*10**8))


def examples():
    # Finite examples of the block-size calculation. No asymptotic inference.
    for n in (64,128,256,512,1024):
        bound=3*n*2**n//100
        lo,hi=n-3,2*n
        while hi-lo>1:
            mid=(hi+lo)//2
            if comb(mid,n-3)<=bound:
                lo=mid
            else:
                hi=mid
        m=lo
        K=comb(m,n-3)
        if not (K<=bound<comb(m+1,n-3)):
            raise ArithmeticError
        if min(2**s*comb(n-3,s)-comb(m,s) for s in range(n-4))<0:
            raise ArithmeticError
        if 2**(n-4)*R(comb(n-3,n-4),comb(m,n-4))!=R(2**(n-4)*(m-n+4),K):
            raise ArithmeticError
        print("n",n,"block",m,"bit length of K",K.bit_length())


if __name__=="__main__":
    mixed()
    examples()
