"""Exact comparisons and small examples for the two-projection construction."""
from fractions import Fraction as F
from itertools import product


def log_bounds(x):
    """Enclose ln(x) for 1 <= x <= 2 by a positive series and geometric tail."""
    x = F(x)
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    lo = sum(2 * z**k / k for k in range(1, 51, 2))
    return lo, lo + 2 * z**51 / (51 * (1 - z*z))


def root_comparison(r):
    return 2**32 * (1 - 2*r)**9 * (1 - 3*r)**6


def constants():
    lo, hi = F(".30052"), F(".30053")
    assert root_comparison(lo) > 1 > root_comparison(hi)
    f1, f2 = 1 - 2*hi, 1 - 3*hi
    assert 16 * f1**3 > 1 and 2**192 * f1**21 * f2**42 > 1
    assert 16 * f2 > 1 and 1 - 2*lo < F(1, 2)
    for _ in range(52):
        mid = (lo + hi) / 2
        if root_comparison(mid) > 1:
            lo = mid
        else:
            hi = mid
    l2, u2 = log_bounds(2)
    l, u = log_bounds(F(3, 2))
    a, A = l/u2, u/l2
    b, B = 3*lo - A, 3*hi - a
    assert 0 < b < B < a < A < 2*lo < 3*hi < F(".99")
    low, high = (1 - A*A - B*B)*l2, (1 - a*a - b*b)*u2
    assert F(".38648369511855") < low < high < F(".38648369511857")
    print("Rational comparisons passed. Rounded estimates")
    print("Selector %.14f  dimensions %.14f %.14f  bound %.14f" %
          (lo, a, b, low))


def dot(v, z):
    return (v & z).bit_count() % 2


def subspaces(d):
    """All subspaces of the binary d-space, as frozensets."""
    family = {frozenset({0})}
    for v in range(1, 2**d):
        family |= {U | {u ^ v for u in U} for U in family}
    return sorted(family, key=len)


def rank_profiles():
    count = pair_count = 0
    for d, expected in enumerate([(1, 0, 0), (1, 3, 0), (1, 9, 6), (1, 21, 42)]):
        spaces = subspaces(d)
        full = spaces[-1]
        for A, B in product(spaces, repeat=2):
            counts = [0, 0, 0]
            for a, b in product(A, B):
                rank = 0 if not (a or b) else 2 if a and b and a != b else 1
                counts[rank] += 1
                # Check all three nonzero selectors directly on the two rows.
                wins = sum((x*a ^ y*b) == 0 for x, y in [(1, 0), (0, 1), (1, 1)])
                assert wins == [3, 1, 0][rank]
                pair_count += 1
            if A == B == full:
                assert tuple(counts) == expected
            for k in [1, 2]:
                assert sum(counts[k:]) * 4**d <= sum(expected[k:]) * len(A) * len(B)
            count += 1
    print("Subspace rank profiles", count, "row pairs", pair_count)


def evaluation(v, z, s):
    return (dot(v[0], z[0]) * (s & 1)) ^ (dot(v[1], z[1]) * (s >> 1))


def column_tests():
    # With one part fixed, each active bit in the other is fresh.
    V = range(4)
    one = two = 0
    for v2, z2, z, zz, s, ss in product(V, V, V, V, range(4), range(4)):
        if not (z and zz and z != zz and s & ss & 1):
            continue
        vals = {(evaluation((v, v2), (z, z2), s),
                 evaluation((v, v2), (zz, z2), ss)) for v in V}
        assert len(vals) == 4
        one += 1
    # Two pairs independent in each part. Their evaluations are jointly fair.
    for z, zz in product(list(product(V, V)), repeat=2):
        if not all(a and b and a != b for a, b in zip(z, zz)):
            continue
        for s, ss in product(range(1, 4), repeat=2):
            vals = [(evaluation(v, z, s), evaluation(v, zz, ss))
                    for v in product(V, V)]
            assert all(vals.count(pair) == 4 for pair in product(range(2), repeat=2))
            two += 1
    print("Single-part evaluation tests", one, "two-part tests", two)


def weights():
    # At a rational value of r, count joint wins with the cutoff directly.
    # Bit positions for a fixed first winner can be set to zero.
    mass = (1, 3, 3, 3)
    tests = 0
    for teams in [((1, 0), (0, 1), (1, 1)), ((1, 3), (2, 1), (3, 2))]:
        for z in product(range(4), repeat=2):
            if z == (0, 0):
                continue
            conflicts = sum(dot(v[0], z[0]) or dot(v[1], z[1]) for v in teams)
            for total, each in [(0, 0), (2, 1), (3, 2)]:
                raw = direct = 0
                for a, b, c in product(range(4), repeat=3):
                    ss = a, b, c
                    if sum(s != 0 for s in ss) < total:
                        continue
                    if min(sum(bool(s & k) for s in ss) for k in (1, 2)) < each:
                        continue
                    changes = [evaluation(v, z, s) for v, s in zip(teams, ss)]
                    mass_abc = mass[a] * mass[b] * mass[c]
                    if not any(changes):
                        direct += mass_abc
                    for bits in product(range(2), repeat=3):
                        if all(bits) and all(t ^ change for t, change in zip(bits, changes)):
                            raw += mass_abc
                assert raw == direct
                assert F(direct, 1000) <= F(2, 5)**conflicts
                tests += 1
    print("Joint-win cutoff checks", tests)


def matrices():
    V = list(product(range(4), range(2)))
    matrices = list(product(range(4), range(4), range(2)))

    def apply(W, v):
        return dot(W[0], v[0]) + 2*dot(W[1], v[0]), W[2]*v[1]

    def transpose(W):
        return tuple(dot(W[0], i) + 2*dot(W[1], i) for i in [1, 2]) + (W[2],)

    tests = orbits = 0
    for guards in [(), ((1, 1),), ((1, 0),), ((2, 1),), ((1, 1), (2, 0))]:
        eligible = [W for W in matrices if all(apply(W, u) == (0, 0) for u in guards)]
        assert len(eligible) * 2**(3*len(guards)) >= 2**5
        for a, b in product(V, repeat=2):
            if a[0] and b[0] and a[0] != b[0] and (a[1] or b[1]):
                assert len({(apply(W, a), apply(W, b)) for W in eligible}) == len(eligible)
                orbits += 1
        for W in eligible:
            T = transpose(W)
            for i, j in product(V, repeat=2):
                xx, yy = apply(T, i), apply(W, j)
                for s in range(4):
                    assert evaluation(j, xx, s) == evaluation(i, yy, s)
                    assert all(evaluation(u, xx, 3) == 0 for u in guards)
                    tests += 1
    print("Translation and guard comparisons", tests, "free actions", orbits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    constants()
    rank_profiles()
    column_tests()
    weights()
    matrices()
