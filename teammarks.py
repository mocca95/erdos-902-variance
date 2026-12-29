"""Exact comparisons and finite tests for binary tournaments with team marks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import prod


Q, A, C = 2, F(".516"), F(".5087")
P, W = F(".49999999999"), F(".500001")
ALPHA, BETA = F(".74"), F(".01")
EPS, T, R = F(".001"), F(".5002585"), F(".322")


@lru_cache(None)
def ln_bounds(x):
    """Bound the tail of 2 atanh(z) by a geometric series."""
    x = F(x)
    assert x > 0
    z = (x - 1) / (x + 1)
    partial = sum(2 * z**j / j for j in range(1, 101, 2))
    error = 2 * abs(z)**101 / (101 * (1 - z*z))
    return partial - error, partial + error


def log2_bounds(x):
    quotients = [a/b for a in ln_bounds(x) for b in ln_bounds(2)]
    return min(quotients), max(quotients)


def constants():
    lo2, hi2 = ln_bounds(2)
    assert 0 < lo2 < hi2 and 0 < A < 1
    threshold = (1 - A*A) * hi2
    assert threshold < C < F(".5088")

    kappa = -log2_bounds(2*(1-W))[0]  # upper bound
    J = -log2_bounds(1-P)[1]          # lower bound
    guard = ln_bounds(2*P)[0] + F(".0001") * ln_bounds(2*W)[0]
    assert 0 < P < F(".5") < W < 1
    assert 0 < kappa < F(".000003") and J > F(".99") and guard > 0

    L = log2_bounds(2*ALPHA)[0]
    reverse_h = (1 + F(".50001") * log2_bounds(1-ALPHA)[0]
                   + F(".49999") * log2_bounds(1-ALPHA*BETA)[0])
    # Reduce 100 to 100/64 for rapid convergence.
    assert 1/BETA == 100
    distance = (L*(1-F(".0002")) - A - F(".000003")) / (
        6 + log2_bounds(F(100, 64))[1])
    assert L > F(".56") and reverse_h > 0 and distance > F(".005")
    assert (F(".56")*(1-F(".0002")) - A - F(".000003")) > (
        6 + log2_bounds(F(100, 64))[1]) * F(".005")

    marked = F(".000999")
    assert 0 < marked < EPS < 1
    reverse_t = (1 + (1-marked) * log2_bounds(1-T)[0]
                   + marked * log2_bounds(1-T*R)[0])
    assert reverse_t > 0
    ratio = (1-EPS) / EPS
    assert ratio == 999
    low, high = (ratio * v for v in ln_bounds(2*T))
    assert F(".5163") < low < high < F(".517")
    assert ratio * lo2 > 690 and ratio * hi2 * kappa < F(".003")
    # For j >= 2, log2(1+4^-j) <= 4^-j / ln(2). The ratio of this
    # upper bound to R^j is decreasing, so checking j=2 suffices.
    assert log2_bounds(F(5, 4))[1] < R
    assert F(1, 4) < R < 1 and F(1, 16) / lo2 <= R**2
    small = F(".5163") * (1-F(".0001")) - F(".52") * F(".0001")
    assert small > F(".5161") > A
    assert F(".5163") + F(".003") < F(".52")
    assert high + F(".003") < F(".52")
    print("Rational comparisons passed. Rounded estimates")
    print("kappa %.12g  J %.12g  guard rate (nats) %.12g" % (kappa, J, guard))
    print("L %.12g  distance using L %.12g  reverse H %.12g  reverse T %.12g" %
          (L, distance, reverse_h, reverse_t))
    print("D %.12g  small-list rate %.12g  threshold %.12g" %
          (low, small, threshold))


# Encode F_2^3 by three bits. Each team vector is uniform, including zero.
DIM = 3
H = Q**DIM
V, NZ = range(H), range(1, H)


def dot(v, z):
    return (v & z).bit_count() % Q


def independent(directions):
    span = {0}
    for z in directions:
        if z in span:
            return False
        span |= {u ^ z for u in span}
    return True


def weighted_moments():
    ordered = []
    for k in range(1, DIM+1):
        tuples = [zs for zs in permutations(NZ, k) if independent(zs)]
        assert len(tuples) == prod(H-Q**j for j in range(k))
        ordered.extend(tuples)
    profiles = [(), (1,), (2,), (1, 1), (2, 1), (1, 1, 1), (1, 2, 3)]
    assignments = checks = 0
    for js in profiles:
        # j_i counts distinct listed tags on team i. Even when two team
        # vectors coincide, the teams and their tag counts remain distinct.
        s = sum(js)
        scale = 4**s
        rows = []
        for vectors in product(V, repeat=len(js)):
            dz = [sum(j*dot(v, z) for j, v in zip(js, vectors)) for z in V]
            rows.append([4**(s-d) for d in dz])  # exact integers
        assignments += len(rows)
        mean = prod((1 + F(1, 4**j))/2 for j in js)
        total_k = sum(sum(row[1:]) for row in rows)
        assert F(total_k, scale*len(rows)) == (H-1)*mean
        for zs in ordered:
            total = sum(prod(row[z] for z in zs) for row in rows)
            assert F(total, scale**len(zs) * len(rows)) == mean**len(zs)
            checks += 1
    print("Tag profiles", len(profiles), "vector assignments", assignments,
          "ordered independent moment checks", checks)


def reserves():
    # Each entry gives the team vector and a list of multiplicities, one
    # per distinct tag. Marks belong to teams, even for equal vectors.
    cases = [[], [(0, [3, 1])], [(1, [1]), (1, [2, 1, 2])],
             [(0, [1, 2]), (3, [3]), (4, [2, 1])],
             [(v, [1]) for v in V]]
    marks = tests = 0
    for teams in cases:
        targets = [(i, tag) for i, (_, counts) in enumerate(teams)
                   for tag, count in enumerate(counts) for _ in range(count)]
        tags = set(targets)
        js = Counter(i for i, tag in tags)
        s, e = len(tags), len(targets)-len(tags)
        mass = marked_win = 0
        for bits in product((0, 1), repeat=len(teams)):
            weight = prod(EPS if bit else 1-EPS for bit in bits)
            mass += weight
            marked_win += weight * prod(T*R if bits[i] else T for i, tag in tags)
            marks += 1
        correction = prod(1-EPS + EPS*R**j for j in js.values())
        assert mass == 1 and marked_win == T**s * correction
        for h, m, g in ((0, 0, 0), (2, 3, 1), (1, 0, 4)):
            n = len(targets) + h + m + g
            base = (1-W)**g / 2**(h+m)
            bonus = 2**e * (2*(1-W))**g  # 2^(e-kappa*g)
            assert 2**n * base * marked_win == bonus * (2*T)**s * correction
            for z in NZ:
                dz = sum(len(counts)*dot(v, z) for v, counts in teams)
                win = prod(ALPHA*BETA if dot(teams[i][0], z) else ALPHA
                           for i, tag in tags)
                assert 2**n * base * win == bonus * (2*ALPHA)**s * BETA**dz
            tests += 1
    print("Mark assignments", marks, "reserve scenarios", tests,
          "hyperplane ratios", tests*len(NZ))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    constants()
    weighted_moments()
    reserves()
