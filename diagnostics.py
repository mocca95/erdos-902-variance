"""Reproducible checks outside the proof. Only standard Python is needed."""
from fractions import Fraction as R
from decimal import Decimal as D, localcontext
from itertools import product
from channel import CASES


def coin(x, p):
    return p if x else 1-p


def dependence(s, lam):
    """Two equal witness bits, two equal sample bits, both vectors fair.

    Couple the first sample bit to G1 by the increasing quantile kernel.
    The second bit has no choice. Its prediction p* is the first bit.
    Compare the posterior with an independent copy of the posterior.
    This example illustrates a probability calculation only.
    """
    half = R(1, 2)
    delta = lam*s*(1-s)

    def mass(j, g, t):
        p = s + delta*(j-half)
        return half*coin(g,p)*coin(t,p)

    mean = shared = fresh = R(0)
    for g,t in product(range(2),repeat=2):
        prob = mass(0,g,t)+mass(1,g,t)
        post = mass(1,g,t)/prob
        bit = min(s,half)/s if g else max(0,half-s)/(1-s)
        mean += prob*bit
        shared += prob*bit*post
        fresh += prob*bit*half
    if not (mean == half and shared > fresh == half**2):
        raise ArithmeticError
    print(f"s={s} shared excess={shared-half**2} fresh excess={fresh-half**2}")


def entropy(x):
    return -x*x.ln()-(1-x)*(1-x).ln()


def F(x):
    return x*x.ln()-(x-1)*(x-1).ln()


def profile():
    """Compare the two formulas for the budget and for mutual information."""
    with localcontext() as ctx:
        ctx.prec = 70
        L = D(2).ln()
        previous = None
        print("i   X_i     B_i*             K_i")
        for i in range(2, 14):
            x = D(2**i-1)
            y = (x-1)/2
            t = (y-1)/2
            w = x-y
            b = L-F(x)+F(w)
            if abs(b-x*(L-entropy(y/x))) > D('1e-60'):
                raise ArithmeticError
            if previous is not None:
                k = x*entropy(y/x)-y*entropy(t/y)-w*L
                if k < 0 or abs(previous-b-k) > D('1e-60'):
                    raise ArithmeticError
                print(f"{i:2}  {int(x):4}  {b:.12f}   {k:.12f}")
            previous = b


if __name__ == '__main__':
    for s, lam in CASES:
        dependence(s, lam)
    profile()
