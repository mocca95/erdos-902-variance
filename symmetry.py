"""Reproducible checks for symmetry.md. Python 3.10+ and standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def constants():
    # log 2 = 2 atanh(1/3) > 2/3 and e < 3.
    assert Q(".001") * Q(2, 3) > Q(".0005")
    assert Q(".30") - Q(1, 8) > Q(17, 100)
    assert Q(25*3*17, 2**15) < 1
    assert 20*Q(1, 100) == Q(".2")
    assert 1-Q(".2")-2*Q(".30") == Q(".2")
    assert 20*Q(1, 100)**2/2 == Q(".001")
    # a^2 2^(-a/2) is decreasing for integer a >= 6 by ratios.
    assert Q(7, 6)**4 < 2
    assert all(a**4 <= 25*2**a for a in range(1, 7))
    print("Rational comparisons passed")


def overlap(A, b, q):
    return sum(((x+b) % q, t) in A for x, t in A)


def active_weight(A, q):
    a = len(A)
    assert 0 < 2*a < q
    values = [overlap(A, b, q) for b in range(q)]
    assert values[0] == a and max(values[1:]) < a
    assert sum(values) == sum(v*v for v in Counter(t for x, t in A).values())
    for v in range(1, a//2+1):
        assert sum(a-x <= v for x in values) <= 1+8*v
    weight = sum(Q(1, 2**(a-x)) for x in values if x)
    assert weight <= 25
    return weight


def translation_checks():
    for q in (5, 7, 11):
        points = list(product(range(q), range(2)))
        high = 0
        count = 0
        for size in range(1, q//2+1):
            for subset in combinations(points, size):
                high = max(high, active_weight(set(subset), q))
                count += 1
        print("q =", q, "sets", count, "max active weight", high)


def vector(j, q, d):
    return tuple(pow(j, i, q) for i in range(d))


def dot(x, y, q):
    return sum(a*b for a, b in zip(x, y)) % q


def bit(i, x, t, j, y, u, q):
    """Bit index from the smaller team first, then the required bit value."""
    assert i != j
    if i > j:
        key, value = bit(j, y, u, i, x, t, q)
        return key, 1-value
    b = dot(vector(j, q, len(x)), x, q)-dot(vector(i, q, len(y)), y, q)
    return (i, j, t, u, b % q), 1


def orbit(q, d):
    # The first d teams are present in this ordered list.
    players = [(j, tuple((j+2*h) % q for h in range(d)), j % 2) for j in range(q)]
    observations = [bit(*a, *b, q) for a, b in combinations(players, 2)]
    orbit_set = set()
    indices = [(i, j) for i in range(d) for j in range(i, d)]
    for coeff in product(range(q), repeat=len(indices)):
        W = [[0]*d for _ in range(d)]
        for (i, j), val in zip(indices, coeff):
            W[i][j] = W[j][i] = val
        shifted = []
        for j, x, t in players:
            v = vector(j, q, d)
            y = tuple((a+dot(row, v, q)) % q for a, row in zip(x, W))
            shifted.append((j, y, t))
        assert [bit(*a, *b, q) for a, b in combinations(shifted, 2)] == observations
        orbit_set.add(tuple(shifted[:d]))
    assert len(orbit_set) == q**(d*(d+1)//2)
    print("q =", q, "d =", d, "ordered orbit", len(orbit_set))

def group(q, d, i, targets, extra):
    """Fixed eligible i,t. Compute overlaps by projections and by bit indices."""
    t = 0
    assert len(set(targets)) == len(targets)
    J = {j for j, _, _ in targets}
    assert i not in J and all(0 <= j < q for j in J)
    A = {j: set() for j in J}
    for j, y, u in targets:
        A[j].add((dot(vector(i, q, d), y, q), u))
    for j in J:
        active_weight(A[j], q)
    max_size = max(Counter(j for j, _, _ in targets).values())
    s = len(targets)+extra
    pad = s-sum(map(len, A.values()))
    vectors = list(product(range(q), repeat=d))
    requirements = {}
    senses = {}
    for x in vectors:
        keys = set()
        for j, y, u in targets:
            key, value = bit(i, x, t, j, y, u, q)
            assert senses.setdefault(key, value) == value
            keys.add(key)
        keys.update(("private", x, h) for h in range(pad))
        assert len(keys) == s
        requirements[x] = keys
    # Distinct candidate indices and distinct fresh teams use disjoint game bits.
    game_keys = set(senses)
    for k in set(range(q))-J:
        for index in (0, 1):
            if (k, index) == (i, t):
                continue
            assert not any(bit(k, x, index, *target, q)[0] in game_keys
                           for x in vectors for target in targets)

    small, large = Q(0), Q(0)
    for z in vectors:
        if not any(z):
            continue
        shifts = {j: dot(vector(j, q, d), z, q) for j in J}
        assert sum(b == 0 for b in shifts.values()) < d
        shares = [overlap(A[j], shifts[j], q) for j in J]
        common = sum(shares)
        term = Q(1, 2**(s-common))
        for x in vectors:
            xp = tuple((a+b) % q for a, b in zip(x, z))
            assert len(requirements[x] & requirements[xp]) == common
            assert term == Q(1, 2**len(requirements[xp]-requirements[x]))
        if sum(b > 0 for b in shares) < d:
            small += term
        else:
            large += term
    r = len(J)
    assert small <= Q(q**d, 2**s)*(1+Q(max_size**2 * 2**max_size, q))**r
    assert large <= comb(r, d)*25**d*Q(2)**(2*d-r)
    bonferroni = Q(q**d, 2**s)*(1-(small+large)/2)
    all_keys = set.union(*requirements.values())
    if len(all_keys) <= 18:
        # Encode each bit by whether it has the required value.
        lookup = {key: k for k, key in enumerate(sorted(all_keys, key=str))}
        masks = [sum(1 << lookup[key] for key in keys) for keys in requirements.values()]
        total = 2**len(lookup)
        counts = [sum(w & mask == mask for mask in masks) for w in range(total)]
        success = Q(sum(v > 0 for v in counts), total)
        assert Q(sum(v-comb(v, 2) for v in counts), total) == bonferroni <= success
        print("  fair assignments", total, "success", success, "two-term bound", bonferroni)
    print("q =", q, "d =", d, "targets", len(targets), "private bits per candidate", pad,
          "few active", small, "many active", large)


if __name__ == "__main__":
    constants()
    translation_checks()
    orbit(5, 2)
    orbit(3, 3)
    group(5, 1, 1, [(0, (0,), 0), (0, (1,), 0), (3, (4,), 0)], 0)
    group(5, 1, 1, [(0, (0,), 0), (0, (1,), 0)], 1)
    group(7, 2, 2, [(0, (0, 0), 0), (0, (5, 1), 0), (0, (4, 2), 0),
                     (1, (4, 0), 0), (4, (2, 3), 1), (6, (3, 4), 0)], 2)
    group(7, 3, 3, [(j, (0, j, 1), 0) for j in (0, 1, 2, 4, 5, 6)], 3)
