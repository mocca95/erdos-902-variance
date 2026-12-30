"""Small exact checks for projecting through random domains, Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


def span(rows):
    space = {0}
    for v in rows:
        space |= {v ^ u for u in space}
    return frozenset(space)


def spaces(n, d):
    return sorted({h for rows in combinations(range(1, 1 << n), d)
                   if len(h := span(rows)) == 1 << d}, key=sorted)


def dim(space):
    size = len(space)
    assert size & (size - 1) == 0
    return size.bit_length() - 1


def apply(columns, x):
    result = 0
    for i, a in enumerate(columns):
        if (x >> i) & 1:
            result ^= a
    return result


def conditional():
    # Directly sample a uniform domain and two independent elements.
    laws = checks = 0
    for n in range(2, 6):
        for d in range(1, n):
            domains = spaces(n, d)
            counts = {y: Counter() for y in range(1 << n)}
            for h in domains:
                for a, b in product(h, repeat=2):
                    counts[a ^ b][h] += 1
            for y, law in counts.items():
                assert set(law) == {h for h in domains if y in h}
                assert set(law.values()) == {1 << d}
                assert Fraction(law.total(), len(domains) << (2*d)) <= Fraction(1, 1 << d)
                laws += 1
                checks += len(law)
    print("conditional laws, positive incidences", laws, checks)


def lifts():
    # Standard projection from binary dimension five to rank r.
    # Enumerate every prescribed difference and every test space.
    domains = spaces(5, 2)
    checks = masses = zero = 0
    for r in (3, 4, 5):
        mask = (1 << r) - 1
        images = {h: {x & mask for x in h} for h in domains}
        for target_dim in (1, 2, 3):
            for test in spaces(r, target_dim):
                for y in range(32):
                    allowed = [h for h in domains if y in h]
                    m = target_dim - int(bool(y & mask) and (y & mask) in test)
                    count = sum(test <= images[h] for h in allowed)
                    assert count * (1 << ((r-2)*m)) <= len(allowed)
                    zero += count == 0
                    checks += 1
                    # The indicator fraction for maps onto the test space.
                    if y in (0, 1) and r in (3, 4):
                        basis = []
                        for x in sorted(test):
                            if x not in span(basis):
                                basis.append(x)
                        columns = basis + [basis[0]]
                        labels = [apply(columns, x) for x in range(1 << len(columns))]
                        for h in allowed:
                            hits = sum(x in images[h] for x in labels)
                            assert hits * len(test) == len(labels) * len(test & images[h])
                            masses += 1
    print("lift bounds, impossible events, label fractions", checks, zero, masses)


def restrictions():
    # Two target blocks draw independent maps. Within each one choose
    # a basis from the target rows and count the resulting binary matrix.
    all_maps = list(product(range(4), repeat=2))
    checks = pairs = 0
    for ys in product(range(4), repeat=4):
        selected = []
        for b in (0, 1):
            basis = []
            for v in ys[2*b:2*b+2]:
                if v not in span(basis):
                    basis.append(v)
            selected.append(basis)
        columns = Counter()
        for d0, d1 in product(all_maps, repeat=2):
            cols = tuple(tuple((v & d[i]).bit_count() & 1
                               for basis, d in zip(selected, (d0, d1))
                               for v in basis) for i in (0, 1))
            columns[cols] += 1
            pairs += 1
        assert len(columns) == 1 << (2*sum(map(len, selected)))
        assert len(set(columns.values())) == 1
        checks += 1
    print("uniform restriction laws, map pairs", checks, pairs)


def ranks():
    bounds = checked = 0
    for a in range(1, 6):
        for c in range(1, 6):
            if a*c > 16:
                continue
            ranks = Counter(dim(span(cols)) for cols in product(range(1 << a), repeat=c))
            for j in range(1+min(a, c)):
                actual = Fraction(sum(v for i, v in ranks.items() if i <= j), ranks.total())
                assert actual <= Fraction(2)**(-(a-j)*(c-j)+j)
                bounds += 1
            checked += ranks.total()
    print("rank tails, matrices", bounds, checked)


if __name__ == "__main__":
    conditional()
    lifts()
    restrictions()
    ranks()
