"""Finite checks for the aggregate tests in forest.md. Python 3.10+.

All enumeration uses integers or fractions. The small trees, biases and caps
exercise the identities and inequalities, not the asymptotic parameter regime.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Enable Python assertions")


# Distinct positions denote players. The first three characters give a team,
# the fourth distinguishes tags. The first character gives the copy minus one.
TARGETS = ("000a", "000b", "001a", "001b", "010a", "100a", "100a", "110a", "200a")
WIDTH = (2, 4, 8)
COST = (0, *WIDTH[:-1])


def excess(players, k):
    return len(players) - len({a[:k] for a in players})


def weighted_counts(players):
    def cost(a):
        return COST[int(a[0])]

    tags = set(players)
    teams = {a[:3] for a in tags}
    loss = sum(map(cost, players)) - sum(map(cost, tags))
    assert 0 <= loss <= WIDTH[-1] * (len(players) - len(tags))

    # Count message rows directly. An active copy starts with all its
    # children, then uses every represented child except one per parent.
    rows = []
    for k in (1, 2, 3):
        children = {a[:k] for a in teams if int(a[0]) < k}
        references = {a[:-1] for a in children if int(a[0]) < k-1}
        rows.append(len(children) - len(references))
    assert sum(rows) == len(teams)
    budget = sum(map(cost, teams)) + sum(b * excess(teams, k)
                                         for k, b in enumerate(WIDTH, 1))
    assert sum(b * r for b, r in zip(WIDTH, rows)) <= WIDTH[0] * len(teams) + 2 * budget


@cache
def savings_law(tags):
    # Enumerate even marks hidden by earlier ones. Bits run shallow to deep.
    # Each node at depth k is marked with probability b_k/32.
    states = [(0, 1)]
    paths = dict.fromkeys(tags, 0)
    for k, b in enumerate(WIDTH, 1):
        for node in sorted({a[:k] for a in tags}):
            bit = len(states)
            for a in tags:
                if a[:k] == node:
                    paths[a] |= bit
            states = ([(mask, mass * (32 // b - 1)) for mask, mass in states] +
                      [(mask | bit, mass) for mask, mass in states])
    law = Counter()
    for mask, mass in states:
        # Use the first marked ancestor as the game index, or the tag.
        games = set()
        for tag, path in paths.items():
            hits = mask & path
            games.add((hits & -hits) or tag)
        law[len(tags) - len(games)] += mass
    return law, len(states)


def first_marks():
    subsets = strict = masks = 0
    for size in range(1, len(TARGETS)+1):
        for players in combinations(TARGETS, size):
            weighted_counts(players)
            tags = tuple(sorted(set(players)))
            e = size - len(tags)
            law, count = savings_law(tags)
            masks += count
            subsets += 1
            mean = Q(sum(s * p for s, p in law.items()), law.total())
            moment = Q(sum((1 << s) * p for s, p in law.items()), law.total())
            expected, lower, survive = Q(0), Q(0), Q(1)
            for k, b in enumerate(WIDTH, 1):
                theta = Q(b, 32)
                extra = excess(players, k) - e
                expected += survive * theta * extra
                lower += theta * extra / 2
                survive *= 1-theta
            assert mean == expected >= lower
            # E[2^S] >= 2^E[S] after clearing the rational exponent.
            lhs, rhs = moment ** mean.denominator, 1 << mean.numerator
            assert lhs >= rhs and (lhs == rhs) == (len(law) == 1)
            strict += lhs > rhs
    assert 0 < strict < subsets == 2**len(TARGETS)-1
    print("Player subsets", subsets, "subset/mark pairs", masks,
          "strict Jensen inequalities", strict)


def partitions(n, least=1):
    if n == 0:
        yield ()
    for j in range(least, n+1):
        for tail in partitions(n-j, j):
            yield (j, *tail)


@cache
def pass_probability(sizes, p, cap):
    # Independent reference calculation ignoring forward marks and games.
    if cap < 0:
        return Q(0)
    if not sizes:
        return Q(1)
    return ((1-p) * pass_probability(sizes[1:], p, cap) +
            p * pass_probability(sizes[1:], p, cap-sizes[0]))


@cache
def game_means(reverse):
    # One independent game per reverse player, with win probability a/10.
    # The message x has two bits. Delta independent low bits must be zero.
    inverse = prod(Q(10, a) for a in reverse)
    means = [Q(0)] * 3
    for wins in product((0, 1), repeat=len(reverse)):
        mass = prod(a if won else 10-a for a, won in zip(reverse, wins))
        weight = inverse if all(wins) else 0
        for delta in range(3):
            for x in range(4):
                if x % (1 << delta) == 0:
                    means[delta] += mass * weight
    return tuple(Q(value, 4 * 10**len(reverse)) for value in means)


def conditional_moments():
    cases = small_bias = strict = 0
    for n in range(7):
        for sizes in partitions(n):
            for p in (Q(1, 8192), Q(1, 4)):
                # Store both moments before truncation, by reverse count.
                y, yf = Counter(), Counter()
                for marks in product("NFR", repeat=len(sizes)):
                    mass = prod(1-2*p if m == "N" else p for m in marks)
                    f = sum(j-1 for j, m in zip(sizes, marks) if m == "F")
                    rev = tuple(4+i%3 for i, m in enumerate(marks)
                                if m == "R" for _ in range(sizes[i]))
                    for delta, mean in enumerate(game_means(rev)):
                        y[delta, len(rev)] += mass * mean
                        yf[delta, len(rev)] += mass * mean * f
                for cap in range(n+1):
                    ok = pass_probability(sizes, p, cap)
                    # Fix one forward unit. Only the others can be reverse.
                    forward = sum((j-1) * p * pass_probability(
                        sizes[:i] + sizes[i+1:], p, cap)
                        for i, j in enumerate(sizes))
                    for delta in range(3):
                        ey = sum(y[delta, b] for b in range(cap+1))
                        eyf = sum(yf[delta, b] for b in range(cap+1))
                        assert ey * 2**delta == ok
                        assert eyf * 2**delta == forward
                        assert eyf >= ey * p * (n-len(sizes))
                        strict += eyf > ey * p * (n-len(sizes))
                        cases += 1
                        if cap and n*p <= Q(cap, 1000):
                            assert Q(99, 100) <= ey * 2**delta <= 1
                            assert eyf * 2**delta >= Q(99, 100) * p * (n-len(sizes))
                            small_bias += 1
    assert 0 < strict < cases and 0 < small_bias < cases
    print("Conditional moment cases", cases, "under reverse mean bound", small_bias,
          "strict forward gains after truncation", strict)


def removals(k=1, remaining=TARGETS, f=0, rev=0):
    # All forward/reverse/unmarked histories, even those exceeding a cap.
    # Stop at the tags after checking their residual excess as well.
    for level in range(k, 5):
        assert excess(remaining, level) >= excess(TARGETS, level) - f - rev
    assert f + rev <= len(TARGETS) - len(remaining)
    if k == 4:
        return 1
    units = Counter(a[:k] for a in remaining)
    count = 0
    for marks in product("NFR", repeat=len(units)):
        state = dict(zip(units, marks))
        rest = tuple(a for a in remaining if state[a[:k]] == "N")
        gain = sum(j-1 for a, j in units.items() if state[a] == "F")
        removed = sum(j for a, j in units.items() if state[a] == "R")
        count += removals(k+1, rest, f+gain, rev+removed)
    return count


def branch(prefix, remaining):
    # Deterministic test data. Reverse games here are won on singleton
    # units. Their probability depends on the target copy. A forward
    # mark on a repeated unit can contribute before or after a split.
    k = len(prefix)
    units = Counter(a[:k] for a in remaining)
    mode = prefix[-1] // 4 % 4
    if k == 1 and prefix[0] == 3:
        return Q(0), remaining, 0  # excluded
    if (k == 1 and prefix[0] < 2) or (k > 1 and mode == 0):
        singles = [a for a in units if units[a] == 1]
        if singles:
            unit = max(singles)
            rest = tuple(a for a in remaining if a[:k] != unit)
            return Q(10, 4+int(unit[0])), rest, 0
    if k > 1 and mode in (1, 3):
        repeated = [a for a in units if units[a] > 1]
        if repeated:
            unit = max(repeated) if mode == 1 else min(repeated)
            rest = tuple(a for a in remaining if a[:k] != unit)
            return Q(1), rest, units[unit]-1
    return Q(1), remaining, 0


def descent():
    # Copy two zeros the first block, resolving one of three equations.
    # The remaining two require low(z2)=0 and low(z3)=high(z2).
    # Children cycle through the two-bit messages. Thus Delta=(0,1,1).
    # Use one additional independent perturbation equation, w=1 and e=4.
    arity = tuple(1 << b for b in WIDTH)
    leaves = prod(arity)
    mass, kept, weighted = Q(0), Q(0), Q(0)
    factors = set()
    live = cumulative = 0

    def visit(prefix, remaining, f, weight, probability, factor):
        nonlocal mass, kept, weighted, live, cumulative
        depth = len(prefix)
        if depth == 3:
            live += 1
            mass += probability
            factors.add(factor)
            assert weight / leaves == probability * factor
            if f >= 2:
                kept += probability
                weighted += probability * factor
            return
        children = []
        for i in range(arity[depth]):
            path = prefix + (i,)
            w, rest, gain = branch(path, remaining)
            if depth == 1 and i % 2:
                continue
            if depth == 2 and i % 2 != prefix[1] // 2 % 2:
                continue
            if w:
                children.append((path, w, rest, gain))
        total = sum(w for _, w, *_ in children)
        average = total / arity[depth]
        assert average >= Q(98, 100) / (1 if depth == 0 else 2)
        for path, w, rest, gain in children:
            cumulative += 0 < f < 2 and 0 < gain < 2 and f+gain >= 2
            visit(path, rest, f+gain, weight*w,
                  probability*w/total, factor*average)

    visit((), TARGETS, 0, Q(1), Q(1), Q(1))
    # Independently sum over all leaves, including infeasible messages.
    direct = Q(0)
    for path in product(*(range(d) for d in arity)):
        weight, rest, f = Q(1), TARGETS, 0
        for k in range(1, 4):
            w, rest, gain = branch(path[:k], rest)
            weight *= w
            f += gain
        z2, z3 = path[1] % 4, path[2] % 4
        if f >= 2 and z2 == 2 * (z3 % 2):
            direct += weight * 2**4 * Q(1, 2)
    assert direct / leaves == weighted * 2**3
    assert mass == 1 and 1 < len(factors) < live and cumulative
    assert Q(1, len(TARGETS)) <= kept < 1
    assert direct / leaves >= kept * Q(98, 100)**3 * 2 >= Q(2, len(TARGETS)**2)
    print("Leaves", leaves, "positive paths", live, "normalizer products", len(factors),
          "retained probability", kept, "retained weighted mean", direct / leaves)


if __name__ == "__main__":
    first_marks()
    conditional_moments()
    print("Three-depth removal histories", removals())
    descent()
