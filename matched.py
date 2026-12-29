"""Rational bounds and finite tests for the matched binary model (Python 3.10+)."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


RHOS = (F(".25"), F(".125"), F(".4"))
ALPHAS = (F(".72"), F(".697"), F(".83"))


def ln_bounds(x):
    """For x > 1, sum the first 20 terms of 2 atanh(t) and bound the tail."""
    assert x > 1
    t = (F(x) - 1) / (x + 1)
    partial = sum(2 * t**j / j for j in range(1, 41, 2))
    return partial, partial + 2 * t**41 / (41 * (1 - t*t))


def constants():
    scale = 10**16
    q = isqrt(13 * scale**2)
    assert q*q < 13 * scale**2 < (q+1)**2
    # Enclose 2 alpha* = 5 - sqrt(13).
    lo, hi = 5 - F(q+1, scale), 5 - F(q, scale)
    assert 1 < lo < hi < 2 and hi**2 < 2
    assert F(".697") < lo/2 < hi/2 < F(".72") < F(".83")
    assert (2 - lo)**3 < F(1, 2)  # -log2(2(1-alpha*)) > 1/3
    # Exact product in Q(sqrt(13)). A = sqrt(13)-3, B = (3+sqrt(13))/4.
    a, b = -3, 1
    c, d = F(3, 4), F(1, 4)
    assert (a*c + 13*b*d, a*d + b*c) == (1, 0)

    l2, u2 = ln_bounds(2)
    l = ln_bounds(lo)[0] / u2
    u = ln_bounds(hi)[1] / l2
    assert 0 < l < u < F(1, 2)
    lower, upper = (1 - u*u)*l2, (1 - l*l)*u2
    assert F(".53364") < lower < upper < F(".53365")
    # Round outwards using only integer arithmetic.
    units = 10**12
    left, right = lower*units // 1, -((-upper*units) // 1)
    print(f"Certified coefficient in (0.{left:012d}, 0.{right:012d})")
    print("Verified alpha* bounds, (2 alpha*)^2 < 2, x* > 1/3 and A* B* = 1")


def dot(i, j):
    return (i & j).bit_count() % 2


def main_ratios(rho, alpha, m, r, h):
    """Use S = [0,m) in V = [0,2m), both encoded in binary."""
    V = range(2*m)
    nz = range(1, m)
    # Each entry is one distinct tag. Team indices may coincide. Singleton
    # tags allow tests with r = 0 and both orientations of the main tables.
    tags = [(1, (0,)), (2*m-2, (3,)), (1, (1,))]
    for z in list(nz)*r:
        j = 1 if len(tags) % 2 else 2*m-2
        y = (7*len(tags)+1) % len(V)
        tags.append((j, (y, y ^ z)))
    reserves = list(nz)*h
    n = sum(len(ys) for _, ys in tags) + len(reserves)
    e = r*(m-1)
    assert n == len(tags) + e + h*(m-1)
    weights = (rho/2, (1-rho)/2, (1-rho)/2, rho/2)  # 00, 01, 10, 11
    assert sum(weights) == 1
    # Sum the four table weights directly for each choice of required bits.
    win = {(bit, mask): sum(w for table, w in enumerate(weights)
                            if table & mask == bit*mask)
           for bit in (0, 1) for mask in (1, 2, 3)}
    A, B = 2*(1-alpha), 2*(1-alpha*rho)
    occupied = {j for j, _ in tags}
    ratios = {}
    for i in V:
        if i in occupied:
            continue
        t = 0 if all(dot(i, z) == 0 for z in nz) else m//2
        assert t == sum(dot(i, z) for z in nz)
        expected = 2**e * rho**(r*t) * A**(h*(m-1-t)) * B**(h*t)
        vs_reserves = prod(1 - (alpha*rho if dot(i, z) else alpha)
                           for z in reserves)
        for x in V:
            actual = vs_reserves
            for j, ys in tags:
                mask = 0
                for y in ys:
                    mask |= 1 << (dot(j, x) ^ dot(i, y))
                actual *= win[i < j, mask]
            assert 2**n * actual == expected
        ratios[t] = expected
    assert set(ratios) == {0, m//2}
    return ratios[0], ratios[m//2]


def decay():
    # Include the subcritical case (.25, .697) as a control.
    for rho, alpha in product(RHOS, ALPHAS):
        A, B = 2*(1-alpha), 2*(1-alpha*rho)
        # Test paired main tags even when hyperplane targets alone suffice.
        main_ratios(rho, alpha, 4, 2, 1)
        if A*B < 1:
            m, r, h = (16 if rho == F(".25") else 8), 0, 1
        else:
            m, r, h = 4, 1, 2
        base = main_ratios(rho, alpha, m, r, h)
        for k in (2, 4):
            ratios = main_ratios(rho, alpha, m, k*r, k*h)
            assert ratios == tuple(b**k for b in base)
        control = rho == F(".25") and alpha == F(".697")
        if control:
            assert max(base) > 1
        else:
            assert max(base) < 1
        print(f"rho {rho} alpha {alpha} |S| {m} r {r} h {h}"
              f"  max ratios at scales 1,2,4 (rounded)"
              f"  {float(max(base)):.7f} {float(max(base)**2):.7f}"
              f" {float(max(base)**4):.7f}")


def restricted_teams():
    # Enumerate every subspace W of F_2^3, including {0} and the full space.
    d = 3
    H = 2**d
    V = range(H)
    spaces = tuples = checks = 0
    for mask in range(1, 2**H, 2):
        W = {i for i in V if mask & (1 << i)}
        if any(i ^ j not in W for i, j in product(W, repeat=2)):
            continue
        spaces += 1
        k = d - (len(W).bit_length() - 1)
        assert len(W) == 2**(d-k)
        for n in range(1, 5):
            # Count (ordered iid team tuple, nonzero z) by D_z.
            counts = [0]*(n+1)
            for teams in product(W, repeat=n):
                tuples += 1
                rows = [tuple(dot(z, j) for j in teams) for z in V]
                assert len(set(rows)) <= 2**(d-k)
                for row in rows[1:]:
                    counts[sum(row)] += 1
            assert sum(counts) == (H-1)*len(W)**n
            for rho, alpha in product(RHOS, ALPHAS):
                total = sum(c * (2*alpha)**n * rho**t
                            for t, c in enumerate(counts))
                expected = (F(2**k-1, H) * (2*alpha)**n
                            + (1-F(2**k, H)) * (alpha*(1+rho))**n)
                assert total / (H * len(W)**n) == expected
                checks += 1
    assert spaces == 16
    print("Subspaces", spaces, "ordered tuples", tuples, "reserve means", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    decay()
    restricted_teams()
