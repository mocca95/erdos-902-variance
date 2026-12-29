"""Rational comparisons and finite tests for truncation by active teams."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import ceil, prod


@lru_cache(None)
def ln_bounds(x):
    """Reduce to [1,2], then bound the tail of 2 atanh((x-1)/(x+1))."""
    x = F(x)
    assert x > 0
    if x < 1:
        lo, hi = ln_bounds(1/x)
        return -hi, -lo
    if x > 2:
        lo, hi = ln_bounds(x/2)
        a, b = ln_bounds(2)
        return lo+a, hi+b
    z = (x-1)/(x+1)
    partial = sum(2*z**k/k for k in range(1, 51, 2))
    error = 2*z**51/(51*(1-z*z))
    return partial, partial+error


def log2_bounds(x):
    ratios = [a/b for a in ln_bounds(x) for b in ln_bounds(2)]
    return min(ratios), max(ratios)


def constants():
    alpha, beta = F(".74"), F(".01")
    a, b = ln_bounds(F(7, 4))
    l2, u2 = ln_bounds(2)
    assert 0 < l2 < u2 and 0 < a < b < F(".56")
    low, high = (1-b*b)*l2, (1-a*a)*u2
    assert F(".4760743957") < low < high < F(".4760743958")
    L, upper = log2_bounds(2*alpha)
    assert b < F(".565") < L < upper < 1
    assert 1/beta == 100
    scale = log2_bounds(1/beta)[1]
    assert 0 < scale < 7 and (F(".565")-b)/scale > F(".0007")
    delta = F(1, 100000)
    assert F(".565")*(1-2*delta)-F(".56")-F(".001")*delta > F(".00498")
    assert F(".00498") > F(".0007")*scale
    gains = []
    for theta in (F(".5"), F(".50001")):
        gain = (1 + theta*log2_bounds(1-alpha)[0]
                + (1-theta)*log2_bounds(1-alpha*beta)[0])
        assert gain > 0
        gains.append(gain)
    assert gains[0] > gains[1]
    print("Rational comparisons passed. Rounded estimates")
    print("ln(7/4) %.12g  threshold %.12g  L %.12g  distance %.12g" %
          (a, low, L, (L-b)/scale))
    print("Reverse H at .5 and .50001  %.12g  %.12g" % tuple(gains))


def profile():
    def x(j):
        return F(1, j*2**j)

    n = 56
    assert sum(j*x(j) for j in range(1, n+1)) + F(1, 2**n) == 1
    # Subtract the series for -ln(1-r/2) from that for -ln(1-1/2).
    # Bound each omitted tail by a geometric series with denominator n+1.
    def tail(u):
        return u**(n+1)/((n+1)*(1-u))

    ratios = [F(r) for r in ("0", ".25", ".5", "1", "1.25", "1.75", "1.875")]
    for r in ratios:
        partial = sum((1-r**j)*x(j) for j in range(1, n+1))
        lo, hi = ln_bounds(2-r)
        assert partial-tail(r/2) <= lo <= hi <= partial+tail(F(1, 2))

    # Finite laws for R, written as (mass, value). For the full series
    # ln E(R^j) <= E(R^j)-1 gives the upper bound -E ln(2-R).
    # Independently check negativity with a direct logarithmic sum.
    c = F("1.00055")
    laws = [
        [(F(1), F(".5"))],
        [(F(".1"), F(".25")), (F(".9"), F("1.04"))],
        [(F(".001"), c/4), (F(".999"), c)],
        [(F(".5"), F(0)), (F(".5"), F("1.4"))],
    ]
    for law in laws:
        assert sum(p for p, r in law) == 1
        assert all(p > 0 and 0 <= r < 2 for p, r in law)
        assert sum(p*ln_bounds(2-r)[0] for p, r in law) > 0
        # ln E(R^j) <= j ln 2. Round upper bounds outwards to keep
        # the denominator of the partial sum small.
        upper = ln_bounds(2)[1]/2**24
        for j in range(1, 25):
            moment = sum(p*r**j for p, r in law)
            hi = ln_bounds(moment)[1]
            upper += x(j)*F(ceil(10**16*hi), 10**16)
        assert upper < 0
    print("Profile ratios", len(ratios), "reserve laws", len(laws))


# Use three-bit vectors, including zero, and encode each table by a mask
# whose bit k records the result at index k.
DIM = 3
H = 2**DIM
V, NZ = range(H), range(1, H)
TABLE = (1, 3, 3, 1)  # integer masses, denominator 8


def dot(v, z):
    return (v & z).bit_count() % 2


def tables():
    tests = 0
    assert sum(TABLE) == 8
    for j in range(1, 6):
        for win in (0, 1):
            for indices in product((0, 1), repeat=j):
                success = active = 0
                for masks in product(range(4), repeat=j):
                    if all((t >> k) & 1 == win for t, k in zip(masks, indices)):
                        mass = prod(TABLE[t] for t in masks)
                        success += mass
                        if any(t in (1, 2) for t in masks):
                            active += mass
                assert F(success, 8**j) == F(1, 2**j)
                assert F(active, success) == 1-F(1, 4**j)
                tests += 1
    print("Conditional activity tests", tests)


def active_law(js):
    """Given success, integer masses of active subsets, denominator 4^sum(js)."""
    law = [prod(4**j-1 if mask >> i & 1 else 1 for i, j in enumerate(js))
           for mask in range(2**len(js))]
    assert sum(law) == 4**sum(js)
    return law


def weights(vectors, law, t):
    """Return W_z times sum(law), including W_0 = P(at least t active)."""
    row = []
    for z in V:
        misses = sum(dot(v, z) << i for i, v in enumerate(vectors))
        row.append(sum(w for mask, w in enumerate(law)
                       if mask.bit_count() >= t and not mask & misses))
    return row


def independent(zs):
    span = {0}
    for z in zs:
        if z in span:
            return False
        span |= {u ^ z for u in span}
    return True


def directions():
    ordered = []
    for k in range(1, DIM+1):
        tuples = [zs for zs in permutations(NZ, k) if independent(zs)]
        assert len(tuples) == prod(H-2**j for j in range(k))
        ordered.extend(tuples)
    checks = cuts = 0
    for js in ((), (1,), (2,), (1, 1), (2, 1), (0, 1, 2), (1, 1, 1), (1, 2, 3)):
        law = active_law(js)
        scale = sum(law)
        for t in range(len(js)+2):
            rows = [weights(vs, law, t) for vs in product(V, repeat=len(js))]
            mean = sum(F(w, scale*2**s.bit_count()) for s, w in enumerate(law)
                       if s.bit_count() >= t)
            assert mean <= F(1, 2**t)
            for zs in ordered:
                total = sum(prod(row[z] for z in zs) for row in rows)
                assert F(total, len(rows)*scale**len(zs)) == mean**len(zs)
                checks += 1
            cuts += 1
    print("Profile and cutoff pairs", cuts, "ordered independent products", checks)


def moments():
    # Candidate team 0 has vector u. A tag (i,ys) lists target vectors
    # ys on team i. Negative i reverses the table orientation. Each guard
    # uses a one-row map. Include repeated tags with one or both indices,
    # distinct tags on one team and distinct teams with equal vectors.
    cases = [
        (1, {1: 2}, [(1, [0])], []),
        (3, {-1: 0, 1: 5}, [(-1, [0]), (-1, [4]), (1, [2])], [2]),
        (1, {-1: 6, 1: 3, 2: 4}, [(-1, [0, 2]), (1, [0]), (2, [1])], [1, 2]),
        (1, {-1: 3, 1: 3}, [(-1, [0, 1]), (1, [1]), (1, [4]), (-1, [2])], [3]),
        (2, {-1: 4, 1: 6}, [(-1, [0, 1]), (1, [0, 2])], []),
    ]
    p = F(".49999999999")
    guard = [(1-p)**t.bit_count()*p**(2-t.bit_count()) for t in range(4)]
    tests = cuts = strict = 0
    for u, vs, tags, probes in cases:
        js = [sum(i == team and len(ys) == 1 for i, ys in tags) for team in vs]
        law = active_law(js)
        s, g = len(tags), len(probes)
        e = sum(len(ys)-1 for _, ys in tags)
        need = [[sum(1 << k for k in {dot(vs[i], x) ^ dot(u, y) for y in ys})
                 for i, ys in tags] + [1 << dot(v, x) for v in probes] for x in V]
        full = need[0][:s].count(3)
        success = (1-p)**g / 2**(s+2*full)
        pairs = [[F(0)]*H for _ in range(len(vs)+1)]
        positive = [F(0)]*(len(vs)+1)
        for masks in product(range(4), repeat=s+g):
            mass = F(prod(TABLE[t] for t in masks[:s]), 8**s)
            mass *= prod(guard[t] for t in masks[s:])
            wins = [t if i > 0 else t ^ 3 for t, (i, _) in zip(masks, tags)]
            wins.extend(masks[s:])
            hits = [x for x in V if all(t & b == b for t, b in zip(wins, need[x]))]
            k = len({i for (i, ys), t in zip(tags, masks)
                     if len(ys) == 1 and t in (1, 2)})
            positive[k] += mass*bool(hits)
            for x, y in product(hits, repeat=2):
                pairs[k][x ^ y] += mass
            tests += 1

        for t in range(len(vs)+2):
            cuts += 1
            actual = [sum(row[z] for row in pairs[t:]) for z in V]
            W = [F(w, sum(law)) for w in weights(vs.values(), law, t)]
            q = W[0]
            first, second = actual[0], sum(actual)
            assert first == H*success*q
            T = 0
            for z in NZ:
                dz = sum(dot(vs[i], z) for i, _ in tags)
                assert W[z] <= F(1, 4**max(0, dz-e))
                # Only a repeated tag with a single projection can require
                # another fresh win. It never counts towards the cutoff.
                r = sum(len(ys) > 1 and b != 3 and dot(vs[i], z)
                        for (i, ys), b in zip(tags, need[0]))
                fresh = sum(dot(v, z) for v in probes)
                term = W[z]*(1-p)**fresh
                assert actual[z] == H*success*term/4**r
                T += term
            assert second <= H*success*(q+T)
            strict += second < H*success*(q+T)
            if q:
                assert sum(positive[t:]) >= first**2/second >= H*success*q*q/(1+T)
            else:
                assert second == sum(positive[t:]) == 0
    assert strict > 0
    print("Table assignments", tests, "truncated second moments", cuts,
          "strict bounds after ignoring repeats", strict)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    constants()
    profile()
    tables()
    directions()
    moments()
