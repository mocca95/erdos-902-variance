"""Exact finite checks for two reserve triples and a shared candidate tag."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def constants():
    # ln 2 = 2 atanh(1/3). Bound the tail after degree 3 geometrically.
    z = F(1, 3)
    lo = 2*(z+z**3/3)
    hi = lo + 2*z**5/(5*(1-z*z))
    assert F(".69") < lo < hi < F(".70")
    assert F(256, 10000) < F(".25")*F(".69")
    assert F(320, 10000) < F(".69")
    print("Rational comparisons passed, ln 2 between", lo, "and", hi)


def dot(x, y):
    return (x & y).bit_count() % 2


def reserves():
    # Only the first four coordinates of v matter, in any dimension d >= 4.
    counts = Counter()
    cases = []
    for v in range(16):
        hits = [sum(dot(v, z) == 0 for z in triple)
                for triple in ((1, 2, 3), (4, 8, 12))]
        assert all(h in (1, 3) for h in hits)
        k = sum(hits)
        counts[k] += 1
        for alpha, beta in ((F(".7701"), F(".0001")), (F(".99"), 0), (1, 0)):
            p = (1-alpha)**k * (1-beta)**(6-k)
            assert p <= (1-alpha)**2
            cases.append((p, (1-alpha)**2))
    assert counts == {2: 9, 4: 6, 6: 1}
    print("Perpendicular directions and counts of projections", dict(sorted(counts.items())))
    return cases


# Integer weights for 00, 01, 10, 11. Every fair-marginal law is a
# mixture of the first two laws, including the third example.
SAME, OPPOSITE, MIX = (1, 0, 0, 1), (0, 1, 1, 0), (3, 7, 7, 3)


def local():
    # For any fixed pair of candidate labels, exhaust the possible indices.
    def wins(b, k):
        return (b >> k) & 1

    for law, i, j in product((SAME, OPPOSITE, MIX), range(2), range(2)):
        assert 2*sum(w*wins(b, i) for b, w in enumerate(law)) == sum(law)
        assert 2*sum(w*wins(b, i)*wins(b, j) for b, w in enumerate(law)) <= sum(law)


def joint(H, rows):
    """Track both sets of winning labels, using one draw per distinct tag."""
    full = (1 << H)-1
    states = {(full, full): 1}
    for left, right, law in rows:
        new = Counter()
        for b, w in enumerate(law):
            if not w:
                continue
            # A mask has bit x set if label x reads entry 1. None skips a test.
            l, r = (full if c is None else (0, ~c, c, full)[b] for c in (left, right))
            for (a, h), mass in states.items():
                if a & l and h & r:
                    new[a & l, h & r] += mass*w
        states = new
    den = prod(sum(law) for _, _, law in rows)
    pairs = sum(a.bit_count()*h.bit_count()*w for (a, h), w in states.items())
    common = sum(w for (a, h), w in states.items() if a & h)
    return F(sum(states.values()), den), F(pairs, den), F(common, den)


def tests(cases):
    d, m = 4, 9  # m = n-6
    H = 2**d
    full = (1 << H)-1
    columns = [sum(dot(i, x) << x for x in range(H)) for i in (1, 2, 4, 8, 3, 7, 9, 11, 15)]
    for t in range(m+1):
        rows = [(c, c ^ full if i % 2 else c, MIX) for i, c in enumerate(columns[:t])]
        for c in columns[t:]:
            rows.extend(((c, None, MIX), (None, c, MIX)))
        p, pairs, common = joint(H, rows)
        bound = F(H**2, 2**(2*m-t))
        assert 0 <= common <= p <= pairs <= bound < 1 and p > 0
        # Both tests require the very same six reserve games.
        for q, cap in cases:
            assert q*p <= cap*bound
        if t in (0, 4, 9):
            print("Common tags", t, "joint given reserve wins", p, "upper", bound)

    # Four private complementary tables fix one winner per list. The
    # remaining tables are constant, so every common tag costs one fair bit.
    for t in range(m-d+1):
        rows = [(c, c, SAME) for c in columns[:t]]
        for i, c in enumerate(columns[:m-t]):
            law = OPPOSITE if i < d else SAME
            rows.extend(((c, None, law), (None, c, law)))
        p, pairs, _ = joint(H, rows)
        assert p == pairs == F(H**2, 2**(2*m-t))
        assert any(q*p == cap*p > 0 for q, cap in cases)
    print("Sharp positive joint bounds", m-d+1)

    # All tags shared, with a flipped index on one complementary table.
    rows = [(c, c ^ full if i == 0 else c, OPPOSITE if i < d else SAME)
            for i, c in enumerate(columns)]
    p, pairs, common = joint(H, rows)
    assert common == 0 and p == pairs == F(1, 2**(m-d))
    print("Different winning labels required, joint given reserve wins", p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    local()
    tests(reserves())
