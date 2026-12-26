"""Exact Bernoulli channel certificate in natural logarithms. Python 3.10+.

For each (s, lam) below set d = lam*s*(1-s), g = s+d*(q-1/2),
a = d*min(p/g, (1-p)/(1-g)).  With D denoting Bernoulli divergence, prove

    lam*a*q*(1-q) - q*D(p+a*(1-q) || p) - (1-q)*D(p-a*q || p)
        + 0.08*D(p || s) >= 0.47*lam*d*q*(1-q)

throughout the unit square.  For q = 0 or 1 only the nonnegative last
term remains.  Otherwise divide by q*(1-q) and put u = a/d.  Each of the
two branches p = u*g and p = 1-u*(1-g) uses the whole (u,q) unit square.
"""
from fractions import Fraction as R
from functools import lru_cache


CASES = ((R(1000, 3113), R(34, 100)),
         (R(1000, 6204), R(20, 100)),
         (R(1000, 12402), R(13, 100)))
HALF = R(1, 2)


def cost_upper(p, q, a):
    """Bound the weighted sum of the two divergences divided by q*(1-q).

    For phi(z) = z log(z) + (1-z) log(1-z), the divided cost equals
    a^2 times the second divided difference at the three nodes below.
    The Hermite-Genocchi formula integrates a^2 phi''(z) over the unit
    triangle, z the barycentric combination of the nodes.  Convexity
    of phi'' gives an upper bound by linear interpolation at the three
    vertices.  Each barycentric coordinate has integral 1/6.  This
    bound extends continuously to q = 0,1 and to a = 0.
    """
    if not a:
        return R(0)
    nodes = (p-a*q, p, p+a*(1-q))
    return a**2 * sum(1/(z*(1-z)) for z in nodes) / 6


def certify(s, lam, branch):
    """Cover one branch by dyadic rectangles.

    Each node z and a are separately affine in u and q on this branch.
    Each summand a^2/z + a^2/(1-z) is separately convex by convexity
    of the quadratic perspective, extending by continuity at u = 0.
    Hence the affine reward minus the cost bound is bounded below by
    the minimum of its four corner values.  Also p lies between its
    corner extrema.  Pinsker gives D(p || s) >= 2*(p-s)^2 throughout.
    """
    d = lam*s*(1-s)
    if not (0 < s-d/2 < s+d/2 < 1):
        raise ArithmeticError("Invalid channel parameters")

    @lru_cache(None)
    def corner(u, q):
        g = s + d*(q-HALF)
        p = u*g if branch == 0 else 1-u*(1-g)
        a = d*u
        return p, lam*a - cost_upper(p, q, a) - R(47, 100)*lam*d

    def cover(l, h, v, w, depth):
        ps, margins = zip(*(corner(u, q) for u in (l, h) for q in (v, w)))
        gap = max(R(0), min(ps)-s, s-max(ps))
        q = min(w, max(v, HALF))
        margin = min(margins) + R(4, 25)*gap**2/(q*(1-q))
        if margin > 0:
            return 1, depth, margin
        if depth >= 16:
            raise ArithmeticError((s, lam, branch, l, h, v, w))
        a, b = (l+h)/2, (v+w)/2
        boxes, depths, bounds = zip(*(cover(i, j, k, m, depth+1)
                                     for i, j in ((l, a), (a, h))
                                     for k, m in ((v, b), (b, w))))
        return sum(boxes), max(depths), min(bounds)

    return cover(R(0), R(1), R(0), R(1), 0)


if __name__ == "__main__":
    for s, lam in CASES:
        for branch in (0, 1):
            boxes, depth, margin = certify(s, lam, branch)
            print(f"s={s} lam={lam} branch={branch} boxes={boxes} "
                  f"depth={depth} margin>= {int(10**10*margin)}e-10")
