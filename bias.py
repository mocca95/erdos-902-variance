"""Finite checks for the two auxiliary-target tests. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")


def scalar(x, y):
    return (x & y).bit_count() & 1


def check_active_groups():
    # Three A sites with two copies each. In each group the two binary
    # vectors list the bits against the first and second copies.
    a = 3
    choices = range(1 << a)
    rows = [(1, 1, 0), (1, 1, 2)]
    images = [{sum(scalar(w, u) << i for i, w in enumerate(matrix))
               for u in range(4)} for matrix in rows]
    q = [F(len(image), 2**a) for image in images]
    # Two B targets in the first block. The probabilities for an A group
    # to beat one target are 3/8 in that block and 9/16 in the other.
    p = [F(3, 8), F(9, 16)]
    weights = Counter()
    for bits in product(range(2), repeat=4):
        weight = F(1)
        for i, bit in enumerate(bits):
            win = p[i // 2]
            weight *= win if bit else 1 - win
        active = tuple(j for j in range(2) if all(bits[2*j:2*j+2]))
        weights[active] += weight
    assert sum(weights.values()) == 1
    means = [sum(w for active, w in weights.items() if j in active) for j in range(2)]
    assert means == [t*t for t in p]
    lam = {active: 2 * sum(q[j] for j in active) for active in weights}
    mean = sum(w * lam[active] for active, w in weights.items())
    var = sum(w * (lam[active] - mean)**2 for active, w in weights.items())
    assert mean == 2 * sum(t * z for t, z in zip(means, q))
    assert var == 4 * sum(t * (1-t) * z*z for t, z in zip(means, q))
    assert var <= 2 * mean
    # Directly enumerate the fair bit tables for both groups.
    tables = []
    for image in images:
        tables.append([sum(1 << x for x in choices if (u ^ (x & (u ^ v))) in image)
                       for u, v in product(choices, repeat=2)])
    ratios = []
    for active, weight in sorted(weights.items()):
        direct = Counter()
        for masks in product(*tables):
            bad = 0
            for j in active:
                bad |= masks[j]
            direct[len(choices) - bad.bit_count()] += 1
        size = sum(direct.values())
        first = F(sum(z * freq for z, freq in direct.items()), size)
        second = F(sum(z*z * freq for z, freq in direct.items()), size)
        pred = F(len(choices))
        for j in active:
            pred *= 1 - q[j]
        assert pred == first
        pred2 = F(0)
        for changed in choices:
            both = F(1)
            for j in active:
                good_pairs = sum(not ((x ^ y) & ~changed)
                                 for x, y in product(images[j], repeat=2))
                joint = F(good_pairs, 2**(a + changed.bit_count()))
                both *= 1 - 2*q[j] + joint
            pred2 += len(choices) * both
        assert pred2 == second
        ratios.append(second / first**2)
    # Even assignments changing every copy share the B outcomes.
    for j in range(2):
        hit = F(sum((mask & 1) and (mask >> 7) for mask in tables[j]), len(tables[j]))
        assert hit == q[j]**2
        assert means[j] * hit > (means[j] * q[j])**2
    print("B outcomes and fair tables", 16, size, "active sets", len(weights))
    print("lambda mean and variance", mean, var)
    print("conditional second moment ratios", *(str(x) for x in ratios))


def check_target_forms():
    for g, e in [(1, 3), (2, 4), (3, 5)]:
        forms = range(1 << g)
        hits = 0
        for rows in product(forms, repeat=e):
            hits += any(all(scalar(row, x) for row in rows) for x in range(1, 1 << g))
        prob = F(hits, 1 << (g*e))
        bound = F(2**g-1, 2**e)
        assert 0 < prob <= bound
        print("E target forms", g, e, "soluble", prob, "upper bound", bound)


def check_auxiliary_winners():
    # Three A sites and two fixed E targets. A candidate in E uses two
    # fair edges against the targets and independent binary forms in A.
    a, e, g = 3, 2, 2
    labels = list(product(range(1, 1 << g), repeat=a))
    tables = []
    for edges in range(1 << e):
        for forms in product(range(1 << g), repeat=a):
            wins = sum(1 << i for i, x in enumerate(labels)
                       if edges == (1 << e) - 1
                       and not any(scalar(r, t) for r, t in zip(forms, x)))
            tables.append(wins)
    # Enumerate both E candidates outside the targets.
    counts = [len(labels) - (x | y).bit_count() for x, y in product(tables, repeat=2)]
    first = F(sum(counts), len(counts))
    second = F(sum(c*c for c in counts), len(counts))
    prob = F(1, 1 << (a+e))
    assert first == len(labels) * (1-prob)**2
    pred = F(0)
    for x, y in product(labels, repeat=2):
        distance = sum(r != t for r, t in zip(x, y))
        pred += (1 - 2*prob + prob / 2**distance)**2
    assert pred == second
    print("E witness tables", len(counts), "label pairs", len(labels)**2,
          "second moment ratio", second / first**2)


if __name__ == "__main__":
    check_active_groups()
    check_target_forms()
    check_auxiliary_winners()
