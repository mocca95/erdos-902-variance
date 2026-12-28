"""Rational comparisons and small posterior tests for opposite.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def constants():
    # log 2 = 2 atanh(1/3). Bound the omitted terms by a geometric series.
    log2 = 2 * sum(Q(1, (2*i+1)*3**(2*i+1)) for i in range(10))
    assert log2 + Q(2, 21*3**21) * Q(9, 8) < Q(".69315")
    d, V, rate, cap = map(Q, (".502944", "1.227", ".12499", "1.020"))
    b6, b7 = Q("49.1985"), Q("98.9048")
    assert b7 - 2*b6 == Q(".5078") > d
    assert 198 < 2*b7 + Q(".5") < 2*b7 + d < 199
    assert 396 < 4*b7 + 2*d + Q(".5")
    r, diff, z = Q(1, 198), Q(".0026"), Q(".5013")
    assert d < Q(".503") and Q(".503")*r < diff
    assert (1-diff)/2 == Q(".4987") and (1+diff)/2 == z
    # Lower bound on 4(1-L+r/2)(1-1.006r) via intercept and minimum secant slope.
    c = 4*(1-Q(".69315"))
    assert c == Q("1.2274")
    assert 2 - Q("1.006")*(c + 2*r) > Q(".74")
    assert V*z*z/(1 - 2*V*r*z*z) < Q(".31")
    assert V < c and V*Q(".31") < Q(".74")
    u2, u = Q(".0124"), Q(".112")
    assert 2*V*r < u2 < u*u
    C = (1 + u*diff)**2*(1 + u2*z*z)/(1 - u2*z*z)
    assert C + 2*V*r < cap
    assert 2*(Q("1/4") - diff**2/2)**2 > rate
    den = Q(".25") * cap
    assert 2*rate*cap < den == Q(".255")
    for x, step, H, lower, upper in (
        (198, b7-2*b6, Q(".12849"), Q(".00242"), Q(".00234")),
        (396, d, Q(".12590"), Q(".002957"), Q(".002948")),
    ):
        assert step/2 - d/4 + d*d/(4*x) < H
        gap = rate*V-H
        assert 0 < gap/den < Q(".12")
        lhs = gap**2/den
        rhs = (d-Q(".5")) * x/(x-Q(".5"))
        if x == 198:
            curvature = 4/(199+d)**2 - Q(1, 198**2)
            assert curvature > 0
            rhs -= x*curvature/24
        assert lhs > lower > upper > rhs
        print("X >=", x, "required >", lower, "available <", upper,
              "separation >", lower-upper)
    assert (b7+d)/128 == Q(".776623")
    print("Limiting coefficient", (b7+d)/128)


def posterior(atoms, signs, u, omit=-1):
    m = len(signs)
    q = Q(sum(atoms[0]), m)
    weights = [prod(1+u*z*(x-q) for j, (z, x) in enumerate(zip(signs, row))
                    if j != omit) for row in atoms]
    Z = sum(weights)
    means = [sum(w*row[j] for w, row in zip(weights, atoms))/Z for j in range(m)]
    return weights, means


def case(atoms, u):
    m, k = len(atoms[0]), sum(atoms[0])
    assert u > 0 and all(len(row) == m and sum(row) == k for row in atoms)
    q = Q(k, m)
    direct, prediction, odd, target = [Q(0)]*4
    for signs in product([-1, 1], repeat=m):
        weights, h = posterior(atoms, signs, u)
        opposite, g = posterior(atoms, [-z for z in signs], u)
        # Compare a product-law intersection against the even/odd decomposition.
        cross = sum(a*b*sum(x*y for x, y in zip(v, w))
                    for a, v in zip(weights, atoms) for b, w in zip(opposite, atoms))
        cross /= sum(weights)*sum(opposite)
        assert cross == m*q*q + sum(((x+y)/2-q)**2 - ((x-y)/2)**2
                                    for x, y in zip(h, g))
        # Direct derivative of the negative log likelihood with respect to u.
        direct -= sum(a*sum(z*(x-q)/(1+u*z*(x-q))
                           for z, x in zip(signs, row))
                      for a, row in zip(weights, atoms))/sum(weights)
        for j, z in enumerate(signs):
            a = posterior(atoms, signs, u, j)[1][j]
            delta = a-q
            assert h[j]-q-u*z*q*(1-q) == (
                delta*(1+u*z*(1-2*q)-u**2*q*(1-q))/(1+u*z*delta))
            prediction += u*delta**2/(1-u**2*delta**2)
            odd += z*h[j]
            target += u*a*(1-a)/(1-u**2*delta**2)
    assert direct == prediction > 0
    assert odd == target > 0
    return 2**m


if __name__ == "__main__":
    constants()
    count = 0
    for strings in (("100", "010"), ("1100", "0110", "1001"),
                    ("01101", "01110", "10110", "11001", "11010"),
                    ("001011", "110010", "010011", "110001")):
        atoms = [tuple(map(int, s)) for s in strings]
        for u in (Q(1, 20), Q(1, 9), Q(3, 5)):
            count += case(atoms, u)
    print("Sign observations tested with opposite observations", count)
