"""Small exact checks for the balanced auxiliary tests. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")


def balance():
    # t = 2^delta, u = 2^omega. Raise inequalities to r to avoid roots.
    grid = (F(1), F(9, 8), F(5, 4), F(3, 2), F(2))
    bounds = exact = 0
    for t, u in product(grid, repeat=2):
        for r in range(2, 7):
            net = t**(r - 1) / u
            for b in range(1, 2*r + 2):
                for m in sorted({b // r, (b + r - 1) // r}):
                    a_wins = t**(b - m) * (2 - u)**m
                    b_wins = (2 - t)**(b - m) * u**m
                    assert a_wins**r <= 4**r * net**b
                    assert b_wins**r * net**b <= 4**r
                    bounds += 2
                    if b % r == 0:
                        assert a_wins == ((2 - u) * t**(r - 1))**(b // r)
                        exact += 1
    print("balanced bounds", bounds, "exact complete rounds", exact)


# Three target positions with two disjoint choices at each.
choices = range(8)


def tables(probs, accepts, shared=0):
    # The last shared games are required for every assignment.
    outcomes = Counter()
    ps = [p for p in probs for _ in range(2)] + [F(1, 2)] * shared
    for bits in product(range(2), repeat=len(ps)):
        weight = F(1)
        for bit, p in zip(bits, ps):
            weight *= p if bit else 1 - p
        wins = 0
        if all(bits[6:]):
            for x in choices:
                trial = tuple(bits[2*i + ((x >> i) & 1)] for i in range(3))
                if accepts(trial):
                    wins |= 1 << x
        outcomes[wins] += weight
    assert sum(outcomes.values()) == 1
    return outcomes


def compare(name, trials):
    # Directly count assignments surviving all candidates.
    first = second = F(0)
    for outcome in product(*(dist.items() for dist, _, _ in trials)):
        bad = 0
        mass = F(1)
        for mask, w in outcome:
            mass *= w
            bad |= mask
        count = len(choices) - bad.bit_count()
        first += count * mass
        second += count**2 * mass
    pred1 = F(len(choices))
    for _, q, _ in trials:
        pred1 *= 1 - q
    assert first == pred1
    # Compare with the product of joint probabilities, by changed positions.
    pred2 = F(0)
    for changed in choices:
        both = F(1)
        for dist, q, factor in trials:
            joint = sum(w for mask, w in dist.items()
                        if (mask & 1) and (mask & (1 << changed)))
            assert joint == q * factor(changed)
            both *= 1 - 2*q + joint
        pred2 += len(choices) * both
    assert second == pred2
    print(name, "mean", first, "second moment ratio", second / first**2)


def independent(probs, shared=0):
    dist = tables(probs, all, shared)
    q = F(1, 2**shared)
    for p in probs:
        q *= p

    def factor(changed):
        f = F(1)
        for i, p in enumerate(probs):
            if changed & (1 << i):
                f *= p
        return f

    return dist, q, factor


def moments():
    fair = (F(1, 2),) * 3
    # B-only targets split 2+1. An A group and an external B vertex.
    a = independent((F(3, 8), F(9, 16), F(3, 8)))
    compare("B only", [a, independent(fair)])
    # A sites split 2+1 and two fixed targets in B. A B candidate
    # has two fair edges shared across all assignments.
    b = independent((F(5, 8), F(7, 16), F(5, 8)), shared=2)
    compare("mixed, no active group", [b])
    # Condition on an active A group. Its right side must be (x, x, 0).
    rows = tables(fair, lambda v: v[0] == v[1] and not v[2])

    def fresh_parities(changed):
        return F(1, 2**(bool(changed & 3) + bool(changed & 4)))

    compare("mixed, one active group", [(rows, F(1, 4), fresh_parities), b])


if __name__ == "__main__":
    balance()
    moments()
