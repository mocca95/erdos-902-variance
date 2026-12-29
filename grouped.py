"""Exact finite checks for the grouped construction. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def dot(u, v):
    return (u & v).bit_count() % 2


def span(rows):
    s = {0}
    for r in rows:
        s |= {x ^ r for x in s}
    return tuple(sorted(s))


V = range(8)
spaces = sorted({span(rows) for n in range(4) for rows in combinations(V, n)})
assert len(spaces) == 16


def singletons():
    # Distinct singleton teams can have the same vector. After one win
    # count nonzero z passing all four tests, for every tuple of shifts.
    masks = [sum(1 << z for z in V if z and not dot(z, w)) for w in V]
    good = failures = cases = 0
    for K in spaces:
        for S in combinations_with_replacement(V, 4):
            choices = [[masks[w ^ k] for k in K] for w in S]
            hits = sum((a & b & c & d).bit_count()
                       for a, b, c, d in product(*choices))
            mean = F(hits, len(K)**4)
            size = len(span(K + S))
            assert mean == F(8, size) - 1 + (8 - F(8, len(K))) / 16
            if size == 8:
                assert mean <= F(8, 16)
                good += 1
            elif mean > F(8, 16):
                failures += 1
            cases += 1
    assert 0 < good < cases and good + failures == cases
    print("Singleton multisets with K", cases, "spanning", good,
          "violations without spanning", failures)


def repeated():
    # One tag with shifts K and differences spanning D. A basis of D
    # plus zero realizes the smallest possible number of listed labels.
    tests = []
    for K, D in product(spaces, repeat=2):
        if len(D) > 1:
            hits = [sum(all(not dot(v ^ k, z) for z in D) for k in K)
                    for v in V]
            tests.append((hits, len(K), len(D)))
    tight = cases = 0
    for (a, ka, da), (b, kb, db) in combinations_with_replacement(tests, 2):
        for U in spaces:
            # da * db = 2^e for these minimal lists.
            num = sum(a[v] * b[v] for v in U) * da * db
            den = len(U) * ka * kb
            assert num >= den
            tight += num == den
            cases += 1
    assert 0 < tight < cases
    print("Two repeated tags with U", cases, "tight means", tight)


def guards():
    # Three one-row maps. Two independent directions specify two zero
    # images each, with one map in common. Count the simultaneous zeros.
    maps = list(product(V, repeat=3))
    for z, w in combinations(V[1:], 2):
        hits = sum(not (dot(a, z) or dot(b, z) or dot(b, w) or dot(c, w))
                   for a, b, c in maps)
        assert 16 * hits == len(maps)

    # A singleton of vector 1 and K = <2> leave codimension one. A
    # direction is exceptional if at least two of the maps kill it.
    q, large = F(2, 3), 0
    for rows in maps:
        sep = [sum(dot(a, z) for a in rows) for z in V]
        bad = [z for z in V if sep[z] <= 1]
        if len(bad) > 4:
            assert len(span(bad)) == 8
            large += 1
        else:
            second = sum(q**sep[z] for z in V[1:] for a in (0, 2)
                         if not dot(1 ^ a, z)) / 2
            assert second <= len(bad) - 1 + q**2 * (2**1 - 1 + F(8, 2))
    assert 0 < large < len(maps)
    print("Guard triples", len(maps), "with over four exceptional directions", large)


def marks():
    # Four listed team reserves, marking probability 1/5, cutoff two.
    # States 0,1,2 mean unmarked, marked win, marked loss for the team.
    mean = retained = 0
    for states in product(range(3), repeat=4):
        mass = prod((8, 1, 1)[s] for s in states)
        b = 4 - states.count(0)
        if b <= 2:
            retained += mass
            if 2 not in states:
                mean += mass * 2**b
    assert mean == retained and 0 < retained < 10**4
    print("Mean truncated team weight", F(mean, 10**4))


def joint_law():
    # A tag faces two singleton teams, a third tag with four labels
    # (dependent differences), and two guards. Each coin table has
    # independent Bernoulli(2/3) entries. Count the winning subset of V
    # directly from the games, with integer weights for the tables.
    U, K = span((3, 5)), span((4,))
    targets = [(1, span((3,)), (5,)), (2, span((7,)), (6,)),
               (7, span((2,)), (1, 3, 5, 7))]
    guards, q = (3, 5), F(2, 3)
    wins = []
    for v in U:
        laws = []
        for w, L, ys in targets:
            law = Counter()
            for bit, a, b in product((0, 1), K, L):
                mask = sum(1 << x for x in V if all(
                    bit ^ dot(w ^ a, x) ^ dot(v ^ b, y) for y in ys))
                law[mask] += 1
            laws.append(law)
        for g in guards:
            law = Counter()
            for table in product((0, 1), repeat=2):
                mask = sum(1 << x for x in V if table[dot(g, x)])
                law[mask] += 2**sum(table)
            laws.append(law)
        outcomes = Counter({255: 1})
        for law in laws:
            joined = Counter()
            for (s, a), (t, b) in product(outcomes.items(), law.items()):
                joined[s & t] += a * b
            outcomes = joined
        total = sum(outcomes.values())
        assert total == 8**3 * 3**4
        p = q**len(guards) / 2**len(targets)
        for _, L, ys in targets:
            p *= F(sum(all(not dot(v ^ b, y ^ ys[0]) for y in ys)
                       for b in L), len(L))
        for x, z in product(V, repeat=2):
            pair = (1 << x) | (1 << (x ^ z))
            count = sum(n for s, n in outcomes.items() if s & pair == pair)
            prob = p * q**sum(dot(g, z) for g in guards)
            for w, _, _ in targets:
                prob *= F(sum(not dot(w ^ a, z) for a in K), len(K))
            assert F(count, total) == prob
        first = F(sum(s.bit_count() * n for s, n in outcomes.items()), total)
        second = F(sum(s.bit_count()**2 * n for s, n in outcomes.items()), total)
        hit = 1 - F(outcomes[0], total)
        assert first == len(V) * p
        assert first**2 <= hit * second
        assert second <= first * (1 + F(8, 2**2))
        wins.append(hit)
    assert 0 < wins.count(0) < len(U)
    print("Joint law per v", total, "weighted outcomes, hit probabilities",
          *map(str, wins))


def apply(rows, x):
    return sum(dot(r, x) << j for j, r in enumerate(rows))


def orbit(groups, targets, tight):
    # Each group gives bases for U and K, then a one-row guard map.
    # Check every W, then compare actual ordered tuples of shifted labels.
    teams = [(v, span(K), g) for U, K, g in groups for v in span(U)]
    V4 = range(16)
    changes = {(a, h): {dot(a, x) ^ dot(a, x ^ h) for x in V4}
               for a, h in product(V4, repeat=2)}
    assert all(any(w == v for v, _, _ in teams) for w, _ in targets)
    loss = sum(len(U) * (2 * len(K) + 1) for U, K, _ in groups)
    rank = len(span(w for w, _ in targets)).bit_length() - 1
    lower = 2**(4*rank - loss)
    seen = set()
    accepted = 0
    asymmetric = cancellation = False
    for W in product(V4, repeat=4):
        WT = tuple(apply(W, 1 << j) for j in range(4))
        if any(dot(k, apply(W, v)) or dot(k, apply(WT, v))
               for U, K, _ in groups for v in U for k in K):
            continue
        if any(dot(g, apply(WT, v)) for U, _, g in groups for v in U):
            continue
        accepted += 1
        asymmetric |= W != WT
        seen.add(tuple(y ^ apply(W, w) for w, y in targets))
        for i, (v, K, g) in enumerate(teams):
            dx = apply(WT, v)
            assert all(dot(g, x) == dot(g, x ^ dx) for x in V4)
            for j, (w, L, _) in enumerate(teams):
                if i == j:
                    continue
                dy = apply(W, w)
                for a, b in product(K, L):
                    # The fair bit cancels. Comparing both changes for
                    # every x,y also detects a mistaken transpose.
                    left = changes[w ^ a, dx]
                    right = changes[v ^ b, dy]
                    assert left == right and len(left) == 1
                    cancellation |= left == {1}
    assert asymmetric and cancellation
    assert len(seen) >= lower > 1 and (len(seen) == lower) == tight
    print("Orbit rank", rank, "admissible matrices", accepted,
          "tuples", len(seen), "lower bound", lower)


if __name__ == "__main__":
    singletons()
    repeated()
    guards()
    marks()
    joint_law()
    orbit([((1,), (2,), 1), ((2,), (4,), 2), ((4,), (8,), 4),
           ((8,), (1,), 8)], [(1, 6), (2, 4), (4, 8), (8, 7), (2, 5)], True)
    orbit([((1, 2), (4,), 1), ((4,), (2,), 8)],
          [(1, 3), (2, 7), (3, 5), (4, 8), (3, 9)], False)
