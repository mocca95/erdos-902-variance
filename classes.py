"""Exact finite checks for shared guard maps. Python 3.10+, no dependencies."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, factorial, prod


if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def dot(u, v):
    return (u & v).bit_count() % 2


def span(rows):
    space = {0}
    for row in rows:
        space |= {x ^ row for x in space}
    return space


def intersect(left, right):
    """Unnormalized masses for intersections of independent winner masks."""
    law = Counter()
    for (a, u), (b, v) in product(left.items(), right.items()):
        law[a & b] += u * v
    return law


def check_product(law, size, p):
    total = sum(law.values())
    for mask in range(2**size):
        j = mask.bit_count()
        assert F(law[mask], total) == p**j * (1-p)**(size-j)


def marks():
    # Four reserves face j guards of one class. For each reserve, record
    # its exposure (0 unmarked, 1 shared guard win, 2 shared guard loss),
    # the mask of guards beating it, and the mass over 10 * 5**j.
    h, cutoff, phi, w = 4, 1, F(1, 10), F(3, 5)
    reserves = {}
    exposures = 0
    for j in range(1, 5):
        full = 2**j - 1
        games = [(1, full, 3 * 5**(j-1)), (2, 0, 2 * 5**(j-1))]
        for mask in range(full + 1):
            b = mask.bit_count()
            games.append((0, mask, 9 * 3**b * 2**(j-b)))
        guards = defaultdict(Counter)
        reserves[j] = Counter()
        for outcome in product(games, repeat=h):
            states, masks, masses = zip(*outcome)
            a, b, c, d = masks
            mass = prod(masses)
            guards[states][a & b & c & d] += mass
            reserves[j][sum(1 << i for i, m in enumerate(masks) if not m)] += mass
        total = (10 * 5**j)**h
        assert len(guards) == 3**h
        assert sum(reserves[j].values()) == total
        mean = retained = both = 0
        for states, law in guards.items():
            exposures += 1
            b = h - states.count(0)
            p = 0 if 2 in states else w**(h-b)
            check_product(law, j, p)
            weight = w**(-b) if b <= cutoff and 2 not in states else 0
            assert w**h * weight <= p
            mass = sum(law.values())
            mean += mass * weight
            if b <= cutoff:
                retained += mass
            both += sum(v for m, v in law.items() if m & 3 == 3)
        assert mean == retained
        assert F(retained, total) == sum(comb(h, i) * phi**i * (1-phi)**(h-i)
                                         for i in range(cutoff+1))
        if j >= 2:
            assert F(both, total) == ((1-phi)*w**2 + phi*w)**h > w**(2*h)
    print("Guard exposures", exposures, "mean truncated weight", F(mean, total))

    cases = strict = 0
    for c in range(1, 5):
        for sizes in combinations_with_replacement(reserves, c):
            law = {2**h-1: 1}
            for j in sizes:
                law = intersect(law, reserves[j])
            p = prod((1-phi)*(1-w)**j + phi*(1-w) for j in sizes)
            check_product(law, h, p)
            # Clear the denominator of phi in the geometric mean bound.
            gain = (p / (1-w)**sum(sizes))**phi.denominator
            bound = 2**(phi.numerator * (sum(sizes)-c))
            assert gain >= bound and (gain > bound) == (sum(sizes) > c)
            strict += gain > bound
            cases += 1
    print("Reserve class multisets", cases, "strict gains", strict)


def moments(dim, k, classes, gamma):
    # Restrict the maps to N. Aggregate ordered map lists whenever all
    # direction counts agree, retaining the exact number of lists.
    q, r = (1+gamma)/2, ceil(gamma*classes)
    size = 2**dim
    vectors = range(1, size)
    maps = Counter(tuple(int(any(dot(row, z) for row in rows)) for z in vectors)
                   for rows in product(range(size), repeat=k))
    counts = {(0,)*(size-1): 1}
    for _ in range(classes):
        following = Counter()
        for a, mass in counts.items():
            for b, freq in maps.items():
                following[tuple(i+j for i, j in zip(a, b))] += mass * freq
        counts = following
    total = 2**(dim*k*classes)
    assert sum(counts.values()) == total
    tuples = [t for t in combinations(vectors, r) if len(span(t)) == 2**r]
    ordered = prod(size-2**j for j in range(r))
    assert factorial(r)*len(tuples) == ordered
    prefixes = {tuple(sorted(set(vectors)-span(t))) for j in range(r)
                for t in combinations(vectors, j) if len(span(t)) == 2**j}
    den = q.denominator**classes
    values = [int(q**i * den) for i in range(classes+1)]
    first = moment = tail = dependent = 0
    for counts_by_vector, freq in counts.items():
        p = [0] + [values[i] for i in counts_by_vector]
        weight = sum(p)
        if r == 2:
            score = 2 * sum(p[x]*p[y] for x, y in tuples)
        else:
            assert r == 3
            score = 6 * sum(p[x]*p[y]*p[z] for x, y, z in tuples)
        if weight > (2**r+1)*den:
            assert all(sum(p[x] for x in outside) > den for outside in prefixes)
            assert score > den**r
            tail += freq
        first += freq * weight
        moment += freq * score
        dependent += freq * p[1]*p[2]*p[3]  # 1 xor 2 = 3
    alpha = (q + (1-q)/2**k)**classes
    mean, expected = F(first, total*den), F(moment, total*den**r)
    assert mean == (size-1)*alpha
    assert expected == ordered*alpha**r <= mean**r
    assert F(dependent, total*den**3) != alpha**3
    assert 0 < tail < total and F(tail, total) <= expected
    if r == 2:
        # Check 2^(-Dr/5) using the actual dimension of N for D = 4.
        # The coarser asymptotic estimate need not hold at small sizes.
        D = 4
        assert dim <= classes-D//4
        assert expected**5 <= (size*alpha)**(5*r) <= F(1, 2**(D*r))
    print("Tuple length", r, "ordered map lists", total, "count vectors", len(counts))
    print("  Mean weight sum", mean, "tuple moment", expected, "tail", F(tail, total))


def index(x, row, coset):
    # K = <1>, so the first coordinate indexes the coset of K^perp.
    return dot(row, x) + (2*dot(1, x) if coset else 0)


def joint_law(coset):
    # Two distinct singleton teams with the same vector 2. At a fixed
    # target label, the term independent of x is absorbed by the fair bit.
    # Guards one and two share their row, each has its own game table.
    V, rows, q = range(16), (4, 4, 8), F(3, 5)
    team = Counter(sum(1 << x for x in V if bit ^ dot(2 ^ a, x))
                   for bit, a in product((0, 1), repeat=2))
    winners = intersect(team, team)
    entries = 4 if coset else 2
    for row in rows:
        guard = Counter()
        for table in product((0, 1), repeat=entries):
            mask = sum(1 << x for x in V if table[index(x, row, coset)])
            guard[mask] += 3**sum(table) * 2**(entries-sum(table))
        winners = intersect(winners, guard)
    total = sum(winners.values())
    assert total == 4**2 * 5**(entries*len(rows))
    p = q**len(rows)/4
    for x in V:
        outside = inside = upper = 0
        for z in V:
            pair = (1 << x) | (1 << (x ^ z))
            mass = sum(n for mask, n in winners.items() if mask & pair == pair)
            conditional = F(mass, total)/p
            if dot(1, z):
                fresh = len(rows) if coset else sum(dot(a, z) for a in rows)
                assert conditional == q**fresh/4
                outside += conditional
            elif dot(2, z):
                assert conditional == 0
            else:
                assert conditional == q**sum(dot(a, z) for a in rows)
                if z:
                    inside += conditional
                    upper += q**sum(dot(a, z) for a in set(rows))
        assert inside < upper
        assert (outside <= 4*q**len(rows)) == coset
    first = F(sum(m.bit_count()*n for m, n in winners.items()), total)
    second = F(sum(m.bit_count()**2*n for m, n in winners.items()), total)
    hit = 1-F(winners[0], total)
    assert first == len(V)*p and second == first*(1+inside+outside)
    assert hit >= first**2/second
    print("Coset", coset, "outside", outside, "bound", 4*q**len(rows),
          "inside", inside, "class bound", upper, "hit", hit)


def translations():
    # U = <2,4,8>. A matrix is given by its rows, so row i is
    # P^T e_i. Compare both entries of the index before and after.
    V, rows = range(16), (4, 8)
    U = span((2, 4, 8))
    allowed = moved = 0
    shifts = set()
    for P in product(V, repeat=4):
        if any(dot(P[0], v) for v in U):
            continue
        if any(dot(a, dx) for dx in P[1:] for a in (1, *rows)):
            continue
        allowed += 1
        for v in U:
            dx = 0
            for i, row in enumerate(P):
                if v & (1 << i):
                    dx ^= row
            shifts.add(dx)
            moved += bool(dx)
            assert all(index(x, a, True) == index(x ^ dx, a, True)
                       for x in V for a in rows)
    assert allowed == 2**(16-3*(2+len(rows))) and shifts == {0, 2}
    print("Translations", allowed, "of", 16**4, "nonzero candidate shifts", moved)


if __name__ == "__main__":
    marks()
    moments(3, 4, 6, F(1, 5))
    moments(4, 1, 5, F(1, 2))
    joint_law(True)
    joint_law(False)
    translations()
