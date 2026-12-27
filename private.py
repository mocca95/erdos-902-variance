"""Exact checks for the ten numerical inequalities in private.md."""
from fractions import Fraction as Q


def log_bounds(v):
    assert 1 <= v <= 2
    z = (v - 1) / (v + 1)
    lo = 2 * sum(z**k / k for k in range(1, 41, 2))
    return lo, lo + 2 * z**41 / (41 * (1 - z*z))


def interval_sum(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(c, interval):
    a, b = interval
    return (c*a, c*b) if c >= 0 else (c*b, c*a)


L = log_bounds(Q(2))


def xlogx(x):
    assert x > 0
    v, j = x, 0
    while v < 1:
        v *= 2
        j -= 1
    while v > 2:
        v /= 2
        j += 1
    return scale(x, interval_sum(log_bounds(v), scale(j, L)))


def F(a):
    return interval_sum(xlogx(a), scale(-1, xlogx(a-1)))


def H(a, b):
    """Enclose a h(b/a)."""
    return interval_sum(xlogx(a), scale(-1, xlogx(b)),
                        scale(-1, xlogx(a-b)))


def G(a, b, t):
    return interval_sum(F(a), scale(-1, H(b, t)),
                        scale(-1, H(a-b, 1-t)))


def drop(a, b):
    return interval_sum(F(a), scale(-1, F(a-b)))


def above(value, bound):
    if value[0] <= Q(bound):
        raise ArithmeticError(bound)


def below(value, bound):
    if value[1] >= Q(bound):
        raise ArithmeticError(bound)


def main():
    a, b, m = map(Q, ("2.562", "2.585", "5.694"))
    above(interval_sum(drop(a, 1), scale(-1, L)), ".000096")
    above(drop(m, a), ".684")
    above(interval_sum(drop(m, b), scale(-1, L)), ".000030")
    above(drop(b, 1), ".681")
    above(interval_sum(drop(b, Q("1.012")), scale(-1, L)), ".00023")
    below(interval_sum(L, scale(-1, drop(b, 1))), ".01181")
    above(G(a, Q(1), Q(".577")), ".1201")
    above(G(b-1, Q(".988"), Q(".577")), ".01259")
    below(H(m, Q(".012")), ".08594")
    below(H(m, Q(".001")), ".009648")
    print("All ten rational comparisons passed.")


if __name__ == "__main__":
    main()
