"""Finite checks for the two-direction reserve argument. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")

Q = 5
A = F(396, 1000)
GAMMA = F(3965, 10000)
C = F(6464, 10000)
ALPHA = F(894, 1000)
BETA = F(481, 1000)
ALPHA0 = F(4, 5)
BETA0 = F(1, 10)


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
    lowq = log_bounds(Q)[0]
    assert 0 < low2 < high2 < lowq
    assert 0 < GAMMA < 1 and A < GAMMA
    assert 1 < 2 * ALPHA < 2 and 1 < 2 * ALPHA0 < 2
    assert ALPHA0 / BETA0 == 8
    assert 0 < BETA < F(1, 2)
    g1 = 1 + (log_bounds(1-ALPHA0)[0] + 4*log_bounds(1-BETA0)[0]) / (5*low2)
    g2 = 1 + sum(
        comb(2, j) * 4**j * log_bounds(1 - ALPHA*BETA**j)[0]
        for j in range(3)
    ) / (25*low2)
    lam_L = log_bounds(2*ALPHA)[0] / (2*log_bounds(1/BETA)[1])
    spike = F(99, 100) * log_bounds(2*ALPHA0)[0] / high2 - F(3, 20)
    threshold = high2 - A*A*low2**2/log_bounds(Q)[1]
    assert min(g1, g2, lam_L) > GAMMA
    assert lam_L > F(39698, 100000) and g2 > F(397, 1000)
    assert spike > A and threshold < F(64634, 100000) < C
    print("Rational comparisons passed. Rounded bounds")
    print("g1 %.10f  g2 %.10f  lambda L %.10f  spike %.10f  threshold %.10f" %
          tuple(map(float, (g1, g2, lam_L, spike, threshold))))


V = list(product(range(Q), repeat=2))
NZ = V[1:]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % Q


def independent(z, w):
    return (z[0]*w[1] - z[1]*w[0]) % Q != 0


def projections():
    # Exhaust all lists of length 5 through the origin, sufficient up to
    # translation and permutation. Other lengths use pointwise comparisons.
    tests = tight = 0
    for tail in combinations(NZ, Q - 1):
        collision = full = 0
        for i in V:
            vals = {0, *(dot(i, y) for y in tail)}
            collision += Q-len(vals)
            full += len(vals) == Q
        assert collision >= 20 >= full
        tight += collision == full
        tests += 1
    assert tight == Q+1
    print("Five-point lists through zero", tests, "tight", tight)


def indices():
    targets = [((1, 0), (3, 4)), ((0, 1), (2, 0)), ((1, 3), (0, 4))]
    vectors = [j for j, _ in targets]
    orbit = set()
    for a, b, c, d in product(range(Q), repeat=4):
        def move(y, j):
            return ((y[0]+a*j[0]+b*j[1]) % Q, (y[1]+c*j[0]+d*j[1]) % Q)
        moved = tuple(move(y, j) for j, y in targets)
        orbit.add(moved)
        for i in V:
            if i in vectors:
                continue
            shift = ((a*i[0]+c*i[1]) % Q, (b*i[0]+d*i[1]) % Q)
            for (j, y), yp in zip(targets, moved):
                assert (dot(j, shift)-dot(i, yp)+dot(i, y)) % Q == 0
    assert len(orbit) == Q**4
    print("Orbit and transpose matching", len(orbit))


def overlap():
    # Enumerate independently chosen outcomes on every projection value.
    tests = 0
    for size in range(1, Q+1):
        for vals in combinations(range(Q), size):
            required = set(vals)
            for shift in range(Q):
                shifted = {(x+shift) % Q for x in vals}
                single = double = 0
                for bits in product(range(2), repeat=Q):
                    winners = {k for k, bit in enumerate(bits) if bit}
                    if required <= winners:
                        single += 1
                        double += shifted <= winners
                assert single == 2**(Q-size)
                assert double * 2**len(shifted-required) == single
                if shift and size < Q:
                    assert 2*double <= single
                tests += 1
    print("Projection overlap tests", tests)


def reserves():
    cases = [
        [(1, 0)]*6,
        [(0, 0), (1, 0), (0, 1), (1, 2)],
        [(0, 1)]*2 + [(1, 2)]*4 + [(2, 1)],
        V,
    ]
    pairs = [(z, w) for z in NZ for w in NZ if independent(z, w)]
    assert len(pairs) == 24*20
    for z, w in pairs:
        m = [int(dot(i, z) != 0)+int(dot(i, w) != 0) for i in V]
        assert [m.count(k) for k in range(3)] == [1, 8, 16]
    for tags in cases:
        dz = {z: sum(dot(j, z) != 0 for j in tags) for z in NZ}
        weights = {z: F(1, 2**dz[z]) for z in NZ}
        k = sum(weights.values())
        t = max(weights.values())
        cross = 0
        for z, w in pairs:
            prob = F(1)
            for j in tags:
                power = int(dot(j, z) != 0) + int(dot(j, w) != 0)
                prob *= ALPHA * BETA**power
            assert prob == ALPHA**len(tags) * BETA**(dz[z]+dz[w])
            cross += weights[z]*weights[w]
        assert 0 <= k*k - cross <= 4*t*k
    print("Independent reserve types", len(pairs), "rank and multiplicity cases", len(cases))


if __name__ == "__main__":
    constants()
    projections()
    indices()
    overlap()
    reserves()
