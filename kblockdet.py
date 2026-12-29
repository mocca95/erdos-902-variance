"""Exact checks for disjoint supports and repeated group copies. Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")


def scalar(a, b):
    return (a & b).bit_count() & 1


def image(rows):
    return {sum(scalar(w, u) << i for i, w in enumerate(rows)) for u in range(4)}


def verify_joint():
    # Two disjoint row relations. Multiplying each row by the same
    # arbitrary map would still preserve both relations.
    n = 5
    supports = (0b00011, 0b11100)
    count = exact = 0
    for a, b, c in product(range(4), repeat=3):
        rows = (a, a, b, c, b ^ c)
        admissible = image(rows)
        for mask in range(1 << n):
            fresh = sum(bool(s & ~mask) for s in supports)
            for first in admissible:
                second = [x for x in range(1 << n) if not ((x ^ first) & mask)]
                direct = Fraction(sum(x in admissible for x in second), len(second))
                bound = Fraction(1, 2**fresh)
                assert direct <= bound
                exact += direct == bound
                count += 1
    print("conditional parity bounds, including equalities", count, exact)


def verify_second_moment():
    # Two outside groups, three target sites and two copies per site.
    n = 3
    assignments = list(range(1 << n))
    bit_tables = [(u, v) for u, v in product(assignments, repeat=2)]
    def successes(rows):
        valid = image(rows)
        histogram = Counter()
        for u, v in bit_tables:
            success = frozenset(a for a in assignments if (u ^ (a & (u ^ v))) in valid)
            histogram[success] += 1
        return histogram
    rows = ((1, 1, 0), (1, 1, 1), (2, 2, 3), (0, 0, 1))
    laws = [successes(matrix) for matrix in rows]
    ratios = []
    for i, j in product(range(len(laws)), repeat=2):
        weighted = [(len(assignments)-len(s | t), w*z)
                    for s, w in laws[i].items() for t, z in laws[j].items()]
        first = sum(count*weight for count, weight in weighted)
        second = sum(count*count*weight for count, weight in weighted)
        direct = Fraction(second * len(bit_tables)**2, first**2)
        calculated = 0
        for changes in assignments:
            value = 1
            for index in (i, j):
                valid = image(rows[index])
                q = Fraction(len(valid), 2**n)
                pairs = sum(not ((x ^ y) & ~changes) for x, y in product(valid, repeat=2))
                joint = Fraction(pairs, (1 << n) << changes.bit_count())
                value *= (1 - 2*q + joint)/(1-q)**2
            calculated += value
        assert direct == calculated / len(assignments)
        ratios.append(direct)
    print("copy second moments, minimum and maximum ratios", len(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    verify_joint()
    verify_second_moment()
