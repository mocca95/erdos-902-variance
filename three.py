"""Exact checks for binary Schütte tournaments with three reserve populations."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod

Q = 2
A = F(479, 1000)
C = F(53415, 100000)
ALPHA = F(697, 1000)
REPEAT_MAIN = F(499999, 1000000)
GUARD_MAIN = F(4999999, 10000000)
GUARD_RESERVE = F(51, 100)


@lru_cache(None)
def log_bounds(x):
    """Enclose ln(x) by the odd-power expansion in (x-1)/(x+1)."""
    x = F(x)
    assert x > 0
    z = (x - 1) / (x + 1)
    terms = 80
    value = sum(2 * z ** (2*i+1) / (2*i+1) for i in range(terms))
    error = 2 * abs(z) ** (2*terms+1) / ((2*terms+1) * (1 - z*z))
    return value-error, value+error


def constants():
    low2, high2 = log_bounds(2)
    assert 0 < low2 < high2 and 0 < 2*A < 1
    threshold = high2 * (1-A*A)
    assert threshold < C < F(5342, 10000)
    L_low = log_bounds(2*ALPHA)[0] / high2
    L_high = log_bounds(2*ALPHA)[1] / low2
    c_high = -log_bounds(2*REPEAT_MAIN)[0] / low2
    kappa_high = -log_bounds(2*(1-GUARD_RESERVE))[0] / low2
    j_low = -log_bounds(1-GUARD_MAIN)[1] / high2
    rev_h = 1 + (log_bounds(1-ALPHA)[0] + log_bounds(1-ALPHA/4)[0]) / (2*low2)
    rev_m = log_bounds(2*(1-REPEAT_MAIN))[0] / high2
    rev_g = log_bounds(2*(1-GUARD_MAIN))[0] / high2
    guards = log_bounds(2*GUARD_MAIN)[0] + log_bounds(2*GUARD_RESERVE)[0]/10000
    rate, cap, loss = F(4792, 10000), F(48, 100), F(3, 100)
    assert rate < L_low <= L_high < cap
    assert 0 < c_high < F(3, 1000000) < F(1, 100000)
    assert 0 < kappa_high < loss
    assert rev_h > F(5, 10000) and min(rev_m, rev_g, guards) > 0
    assert cap + loss + (1+cap)*loss < F(56, 100) < F(99, 100) < j_low
    small = rate * (1-F(1, 10000)) - (1+cap)/100000 - F(56, 100)/10000
    assert small > A
    print("Rational comparisons passed. Rounded estimates")
    print("L %.10f  c %.10f  kappa %.10f  J %.10f" %
          (L_low, c_high, kappa_high, j_low))
    print("Reverse gains H %.10f  M %.10f  G %.10f  guard rate (nats) %.10f" %
          (rev_h, rev_m, rev_g, guards))
    print("Small-list rate %.10f  threshold %.10f" % (small, threshold))


# Encode vectors of F_2^3 by three bits. Addition is XOR.
D = 3
V = range(Q**D)
NZ = V[1:]
WEIGHTS = [F(k, 8) for k in (1, 3, 3, 1)]  # 00, 01, 10, 11


def dot(i, y):
    return (i & y).bit_count() % Q


def projections():
    # Enumerate both orientations of the table and every nonempty target
    # vector set. The zero team participates in the unconditioned average.
    assert sum(WEIGHTS) == 1 and WEIGHTS == WEIGHTS[::-1]
    for winner in (0, 1):
        win = {mask: sum(w for t, w in enumerate(WEIGHTS)
                         if t & mask == winner*mask) for mask in (1, 2, 3)}
        assert win[1] == win[2] == F(1, 2) and win[3] == F(1, 8)
        for mask in win:
            moved = ((mask & 1) << 1) | (mask >> 1)
            assert win[mask | moved]/win[mask] == (1 if mask == 3 else F(1, 4))
    tests = pairs = 0
    for size in range(1, len(V)+1):
        for points in combinations(V, size):
            full = gain = 0
            for i in V:
                mask = sum(1 << v for v in {dot(i, y) for y in points})
                full += mask == 3
                exponent = size - (3 if mask == 3 else 1)
                assert 2**size * win[mask] == F(2)**exponent
                gain += exponent
            assert gain == len(V)*(size-1) - 2*full >= 0
            if size == 2:
                assert 2*full == len(V) and gain == 0
                pairs += 1
            tests += 1
    assert tests == 2**len(V)-1
    print("Projection sets", tests, "pairs with zero mean gain", pairs)


def orbit():
    # Rows of W act on targets, W^T on candidates. A probe row u requires Wu=0.
    basis = (1, 2, 4)
    targets = [(0, 3), (1, 5), (2, 1), (4, 6), (1, 2)]
    sizes = []
    for rank, probes in enumerate(([], [3, 3], [3, 5, 6], basis)):
        seen = set()
        for rows in product(V, repeat=D):
            def move(j):
                return sum(dot(row, j) << k for k, row in enumerate(rows))
            if any(move(u) for u in probes):
                continue
            moved = tuple(y ^ move(j) for j, y in targets)
            seen.add(moved)
            for i in V:
                shift = sum(dot(i, move(e))*e for e in basis)
                assert all(dot(u, shift) == 0 for u in probes)
                for (j, y), yp in zip(targets, moved):
                    assert dot(j, shift) == dot(i, yp) ^ dot(i, y)
        assert len(seen) == Q**(D*(D-rank))
        sizes.append(len(seen))
    print("Orbit sizes with probe ranks 0 through 3", *sizes)


def probes():
    # One row annihilates z, another annihilates z and w. Distinct nonzero
    # binary vectors are independent, even when a constraint shares a row.
    tests = large = 0
    for z, w in product(NZ, repeat=2):
        if z != w:
            count = sum(dot(u, z) == dot(v, z) == dot(v, w) == 0
                        for u, v in product(V, repeat=2))
            assert Q**3 * count == len(V)**2
            tests += 1
    for u, v in product(V, repeat=2):
        bad = [z for z in V if dot(u, z) == dot(v, z) == 0]
        if len(bad) > Q:
            assert len(set(bad) - {0}) >= 2
            large += 1
    assert large == 1 + 3*len(NZ)
    print("Shared-probe tests", tests, "large common kernels", large)


def moments():
    # Each example includes one H and one M target. Their outcomes are
    # shared by all candidates in the tag. Each guard has a one-row map.
    cases = [
        (0, [(1, [1])], [2], 1),
        (1, [(0, [0, 1])], [0], 1),
        (1, [(2, [0, 2]), (3, [0, 1])], [1, 2], 2),
        (3, [(2, [2, 4, 5]), (4, [1]), (2, [0, 1])], [2, 2], 1),
        (5, [(2, [0, 1]), (3, [1, 2]), (6, [0, 1])], [4, 3], 5),
    ]
    success_g = 1-GUARD_MAIN
    gw = [success_g**k * GUARD_MAIN**(Q-k) for k in range(Q+1)]
    tests = 0
    for i, tags, probes, h in cases:
        assert all(i != j for j, _ in tags)
        shared = (1-(ALPHA/4 if dot(i, h) else ALPHA)) * (1-REPEAT_MAIN)
        req = [[sum(1 << v for v in {dot(j, x) ^ dot(i, y) for y in ys})
                for j, ys in tags] + [1 << dot(u, x) for u in probes] for x in V]
        s, g = len(tags), len(probes)
        ex = ex2 = positive = F(0)
        for tables in product(range(4), repeat=s+g):
            weight = shared * prod(WEIGHTS[t] for t in tables[:s])
            weight *= prod(gw[t.bit_count()] for t in tables[s:])
            # A candidate on the later team needs zeros in the main table.
            wins = [t if i < j else t ^ 3 for t, (j, _) in zip(tables, tags)]
            wins.extend(tables[s:])
            hits = sum(all(t & b == b for t, b in zip(wins, row)) for row in req)
            ex += hits * weight
            ex2 += hits**2 * weight
            positive += bool(hits) * weight
            tests += 1
        full = req[0][:s].count(3)
        repeats = sum(len(ys)-1 for _, ys in tags)
        assert full <= repeats
        assert ex == len(V)*shared*success_g**g/2**(s+2*full)
        pair_sum = K = K_U = T_U = ordinary = exceptional = 0
        for z in NZ:
            dz = sum(dot(j, z) for j, _ in tags)
            b = sum(dot(u, z) for u in probes)
            singles = sum(dot(j, z) and mask != 3
                          for (j, _), mask in zip(tags, req[0]))
            pair_sum += success_g**b / 4**singles
            K += F(1, 4**dz)
            K_U += success_g**b / 4**dz
            T_U += success_g**b / 4**max(0, dz-repeats)
            if b < g-1:
                exceptional += 1
            else:
                ordinary += success_g**b / 4**singles
        assert ex2 == ex*(1+pair_sum)
        assert pair_sum <= 4**full * K_U <= 4**repeats * K
        assert pair_sum <= T_U <= 4**repeats * K_U
        assert T_U <= exceptional + 4**repeats * success_g**(g-1) * K
        assert pair_sum <= exceptional + ordinary
        assert ordinary <= 4**repeats * success_g**(g-1) * K
        assert positive >= ex*ex/ex2 >= ex/(1 + 4**full * K_U)
    print("Moment examples", len(cases), "main and guard table combinations", tests)


def reserves():
    # Distinct tags may share a team. Repetitions within each tag cost
    # the H and M candidates no further games. Guard indices may coincide.
    cases = [[], [(1, [0, 1, 2]), (1, [3])], [(j, [j]) for j in V],
             [(0, [1, 2]), (3, [0, 1, 2]), (4, [0, 2])]]
    tests = 0
    for tags in cases:
        for h, m, g in ((0, 0, 0), (2, 3, 1), (1, 0, 4)):
            s = len(tags)
            e = sum(len(ys)-1 for _, ys in tags)
            n = s+e+h+m+g
            base = (1-GUARD_RESERVE)**g / 2**(h+m)
            bonus = 2**e * (2*(1-GUARD_RESERVE))**g
            assert 2**n * base * REPEAT_MAIN**s == bonus * (2*REPEAT_MAIN)**s
            total = K = 0
            for z in NZ:
                assert sum(dot(i, z) for i in V)*2 == len(V)
                total += base * prod(ALPHA/4 if dot(j, z) else ALPHA for j, _ in tags)
                K += F(1, 4**sum(dot(j, z) for j, _ in tags))
            assert 2**n * total == K * bonus * (2*ALPHA)**s
            for u in V:
                indices = sum(len({dot(u, y) for y in ys}) for _, ys in tags)
                prob = GUARD_MAIN**indices * GUARD_RESERVE**(h+m) / 2**g
                assert 2**n * prob >= (2*GUARD_MAIN)**n * (2*GUARD_RESERVE)**(h+m)
            tests += 1
    print("Reserve scenarios H, M and G", tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    constants()
    projections()
    orbit()
    probes()
    moments()
    reserves()
