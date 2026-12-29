"""Exact checks for Schütte tournaments with two reserve populations."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb

Q = 7
A = F(708, 1000)
C = F(56945, 100000)
ALPHA = F(817, 1000)
ORTH = F(143, 1000)
GUARD_MAIN = F(499999, 1000000)
GUARD_HYPER = F(51, 100)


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
    assert 0 < low2 < high2 < log_bounds(Q)[0]
    assert ORTH > F(1, Q)
    threshold = high2 - A*A*low2**2/log_bounds(Q)[1]
    assert threshold < C < F(5695, 10000)
    L_low = log_bounds(2*ALPHA)[0] / high2
    L_high = log_bounds(2*ALPHA)[1] / low2
    kappa_high = -log_bounds(2*(1-GUARD_HYPER))[0] / low2
    j_low = -log_bounds(1-GUARD_MAIN)[1] / high2
    rev_h = 1 + (ORTH*log_bounds(1-ALPHA)[0]
                 + (1-ORTH)*log_bounds(1-ALPHA/2)[0]) / low2
    rev_g = log_bounds(2*(1-GUARD_MAIN))[0] / high2
    guards = log_bounds(2*GUARD_MAIN)[0] + log_bounds(2*GUARD_HYPER)[0]/4000
    rate = F(7084, 10000)
    small = rate * (1-F(1, 4000)) - F(75, 100)/10000
    assert 1 > L_high >= L_low > rate
    assert 0 < kappa_high < F(3, 100)
    assert L_high + kappa_high < F(75, 100) < F(99, 100) < j_low
    assert rev_h > F(4, 10000)
    assert rev_g > F(2, 1000000)
    assert guards > 0 and small > A
    print("Rational comparisons passed. Rounded estimates")
    print("L %.10f  kappa %.10f  j %.10f" % (L_low, kappa_high, j_low))
    print("Reverse gains H %.10f  G %.10f  guard rate (nats) %.10f" %
          (rev_h, rev_g, guards))
    print("Small-list rate %.10f  threshold %.10f" % (small, threshold))


V = list(product(range(Q), repeat=2))
NZ = V[1:]
E1, E2 = (1, 0), (0, 1)


def dot(x, y):
    return (x[0]*y[0]+x[1]*y[1]) % Q


def independent(z, w):
    return (z[0]*w[1] - z[1]*w[0]) % Q != 0


def collisions():
    # Normalized seven-point sets. A noncollinear triple can be sent to
    # 0,e1,e2 by an affine bijection. A collinear seven-set is a whole line.
    # Work with one representative per nonzero projective direction.
    directions = [(1, i) for i in range(Q)] + [E2]
    base = [(0, 0), E1, E2]
    masks = []
    remaining = [v for v in V if v not in base]
    for i in directions:
        mask = 0
        for y in base:
            mask |= 1 << dot(i, y)
        masks.append([mask | (1 << dot(i, y)) for y in remaining])
    tests = 0
    for a, b, c, d in combinations(range(len(remaining)), Q-3):
        losses, full = Q-1, 0  # Zero form, then nonzero multiples.
        for row in masks:
            size = (row[a] | row[b] | row[c] | row[d]).bit_count()
            losses += (Q-1)*(Q-size)
            full += (Q-1)*(size == Q)
        assert losses >= full
        tests += 1
    assert tests == comb(46, 4)
    line = [(i, 0) for i in range(Q)]
    sizes = [len({dot(i, y) for y in line}) for i in V]
    assert sum(Q-s for s in sizes) == sizes.count(Q) == Q*(Q-1)
    print("Normalized projection sets", tests, "and one collinear example")


def orbit():
    # Targets with spanning team vectors. Matrix W acts on target labels,
    # its transpose on candidate labels. A probe row u requires Wu=0.
    targets = [(E1, (2, 1)), (E2, (0, 3)), ((3, 5), (1, 2))]
    counts = []
    for probes, rank in (([], 0), ([(1, 4), (2, 1)], 1), ([E1, E2], 2)):
        seen = set()
        for a, b, c, d in product(range(Q), repeat=4):
            def move(j):
                return ((a*j[0]+b*j[1]) % Q, (c*j[0]+d*j[1]) % Q)
            if any(move(u) != (0, 0) for u in probes):
                continue
            moved = tuple(tuple((s+t) % Q for s, t in zip(y, move(j)))
                          for j, y in targets)
            seen.add(moved)
            for i in V:
                shift = ((a*i[0]+c*i[1]) % Q, (b*i[0]+d*i[1]) % Q)
                assert all(dot(u, shift) == 0 for u in probes)
                for (j, y), yp in zip(targets, moved):
                    assert (dot(j, shift)-dot(i, yp)+dot(i, y)) % Q == 0
        assert len(seen) == Q**(2*(2-rank))
        counts.append(len(seen))
    print("Orbit sizes with probe ranks 0, 1 and 2", *counts)


def probes():
    # For two independently sampled one-row probes u and v, require u
    # to annihilate z, v to annihilate z,w. The three constraints use one
    # shared probe. With any independent z,w exactly Q choices survive.
    checked = 0
    for z in NZ:
        for w in NZ:
            if independent(z, w):
                u_count = sum(dot(u, z) == 0 for u in V)
                v_count = sum(dot(v, z) == dot(v, w) == 0 for v in V)
                assert u_count * v_count == Q
                checked += 1
    assert checked == (Q**2-1)*(Q**2-Q)
    # A set of more than Q bad differences has rank two. Count all pairs
    # of maps whose common kernel exceeds Q in this two-dimensional test.
    large = 0
    for u, v in product(V, repeat=2):
        bad = [z for z in V if dot(u, z) == dot(v, z) == 0]
        if len(bad) > Q:
            assert any(independent(z, w) for z, w in combinations(bad, 2))
            large += 1
    assert large == 1
    print("Independent pairs with shared-probe constraints", checked,
          "large common kernels", large)


def tag_experiments():
    # One main target tag, one H target and one G target. The two
    # independent seven-bit tables describe main and guard comparisons.
    # Compare exact success moments with the overlap and hash calculations.
    q = Q
    all_masks = (1 << q) - 1
    success_g = 1-GUARD_MAIN
    guard_weights = [success_g**k * (1-success_g)**(q-k) for k in range(q+1)]
    cases = [
        ([0], E1, E1, ALPHA),
        ([0, 2], E1, E2, ALPHA/2),
        ([0, 2, 0, 2, 4], (2, 1), E1, ALPHA/2),
        ([0, 1, 2], E1, (3, 2), ALPHA),
        ([0, 1, 2, 4, 6], E2, E2, ALPHA/2),
        (list(range(q)), E2, E1, ALPHA),
    ]
    for vals, j, u, prob_h in cases:
        surv_h = 1-prob_h
        # Win against all main entries with one projection set, then
        # against a guard using a second projection.
        req = [sum(1 << ((dot(j, x)-v) % q) for v in set(vals)) for x in V]
        guard = [1 << dot(u, x) for x in V]
        tables = [[0, 0, 0] for _ in range(q+1)]
        for main_mask in range(all_masks+1):
            hits = [g for b, g in zip(req, guard) if b & main_mask == b]
            for guard_mask in range(all_masks+1):
                n = sum(bool(g & guard_mask) for g in hits)
                stats = tables[guard_mask.bit_count()]
                stats[0] += n
                stats[1] += n*n
                stats[2] += bool(n)
        ex, ex2, positive = [
            surv_h * sum(t[k]*w for t, w in zip(tables, guard_weights)) / 2**q
            for k in range(3)
        ]
        pair_sum = F(0)
        bound = F(0)
        for z in NZ:
            extra = (req[V.index(z)] & ~req[0]).bit_count()
            separated = dot(u, z) != 0
            cost = success_g if separated else F(1)
            pair_sum += cost / 2**extra
            bound += cost / (2 if dot(j, z) and len(set(vals)) < q else 1)
        assert ex == len(V)*surv_h*success_g/2**len(set(vals))
        assert ex2 == ex*(1+pair_sum)
        assert pair_sum <= bound
        assert positive >= ex*ex/ex2 >= ex/(1+bound)
    print("Tag experiments", len(cases), "main and guard tables",
          len(cases)*2**(2*q))


def reserve_weights():
    cases = [([E1]*4, 3), (V, 0), ([E1, E2, (2, 1), (3, 4)], 2)]
    for tags, repeats in cases:
        for g, h in ((0, 0), (3, 2)):
            n = len(tags)+repeats+g+h
            by_games = F(0)
            k = F(0)
            for z in NZ:
                prob = (1-GUARD_HYPER)**g / 2**h
                for j in tags:
                    prob *= ALPHA/2 if dot(j, z) else ALPHA
                by_games += prob
                k += F(1, 2**sum(dot(j, z) != 0 for j in tags))
            assert 2**n*by_games == k * 2**repeats * (2*ALPHA)**len(tags) * (
                2*(1-GUARD_HYPER))**g
    print("Hyperplane weight examples", 2*len(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    constants()
    collisions()
    orbit()
    probes()
    tag_experiments()
    reserve_weights()
