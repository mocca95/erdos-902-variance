"""Numerical audit of the two-copy intersection inequalities with Decimal, Python 3.10+.

This script uses a different entropy formula and adaptive subdivision.
It does not replace the exact rational certificate. No external dependencies.
"""
from decimal import Decimal as D, localcontext
from functools import lru_cache

LEVELS = tuple(map(D, ("1", "2.562183", "5.66995", "11.85091",
                      "24.2118", "48.9261", "98.3544")))
HALF = D("0.5")
TOL = D("1e-35")


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


@lru_cache(None)
def entropy(t):
    # F(t) = ln(t) + (t - 1) ln(t / (t - 1)).
    return t.ln() + (t-1)*(t/(t-1)).ln()


def excess(x, y):
    return entropy(x) - entropy(x-y) - D(2).ln()


def weight(t):
    return (1 - 1/t) / 2


def limit_y(x, b):
    # Enclose the unique zero of excess(x, y) instead of using a fixed cutoff.
    lo, hi = b, x-2
    check(lo < hi and excess(x, lo) < -TOL < TOL < excess(x, hi),
          "failed to bracket the outer budget")
    for _ in range(80):
        mid = (lo+hi)/2
        if excess(x, mid) > 0:
            hi = mid
        else:
            lo = mid
    check(excess(x, hi) > 0, "upper endpoint must exclude larger y")
    return hi


def evaluate(x, b, c, lo, hi):
    # lo = hi gives the pointwise test used by the negative control.
    a, d = -excess(hi, c), -excess(x, lo)
    if min(a, d) < -TOL:
        return None
    a, d = max(D(0), a), max(D(0), d)
    w, v = x-lo, 2*b+HALF-hi
    p = c*(1-c/lo) - HALF*a*(hi-c)**2
    outer = (weight(x)*a).sqrt()
    q = p - x*((2*weight(x)*a).sqrt()-outer + (weight(w)*d).sqrt()/4)
    factor = (1-4*q/hi)/8
    if min(v-1, weight(x)*v*v - 4*hi*hi*a, q, factor) <= TOL:
        return -D(1)
    if (x*w*d.sqrt()/(4*lo))**2 >= w*factor - TOL:
        return -D(1)
    target = (b*lo-c*x)/(x*w)
    return target - (weight(x)*a).sqrt() - (w*d*factor).sqrt()


def adaptive(x, b, c):
    check(x > 2*b+HALF and b*b > c*x and b > 2*c, "failed initial bounds")
    end = limit_y(x, b)
    stack, accepted, discarded = [(b, end, 0)], [], 0
    while stack:
        lo, hi, depth = stack.pop()
        value = evaluate(x, b, c, lo, hi)
        if value is None:
            discarded += 1
        elif value > TOL:
            accepted.append(value)
        else:
            check(depth < 28, f"unresolved interval [{lo}, {hi}]")
            m = (lo + hi)/2
            stack.extend(((lo, m, depth+1), (m, hi, depth+1)))
    check(accepted, "no feasible subintervals")
    return len(accepted), discarded, min(accepted)


def main():
    check(LEVELS[0] == 1, "wrong initial value")
    print("Row 1 checked by the initial bound")
    for i, x in enumerate(LEVELS[1:], 2):
        b = LEVELS[i-2]
        if i % 2:
            count, bad, gap = adaptive(x, b, LEVELS[i-3])
            print(f"Row {i} adaptive leaves {count} accepted, {bad} infeasible,"
                  f" minimum margin {gap:.8E}")
        else:
            gap = excess(x, b)
            check(gap > TOL, f"row {i} failed")
            print(f"Row {i} ordinary margin {gap:.8E}")
    coefficient = (LEVELS[-1]+HALF)/2**len(LEVELS)
    check(coefficient*100000 == 77230, "coefficient mismatch")
    print("Coefficient", coefficient)

    # A failing point, not just a failure to subdivide or to bound Y.
    x, b, c = D("5.70"), LEVELS[1], LEVELS[0]
    y = (b+limit_y(x, b))/2
    gap = evaluate(x, b, c, y, y)
    check(gap is not None and -1 < gap < -TOL, "negative control not detected")
    print(f"Negative control 5.70 rejected at y = {y:.10f}, margin {gap:.8E}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 65
        main()
