"""Finite diagnostics for the pair merger. Uses Python 3.10+ and no packages."""
from itertools import combinations
from collections import Counter
from math import comb
from random import Random


def labels(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def masks(V, n):
    return [sum(1 << x for x in t) for t in combinations(tuple(V), n)]


def common(out, T):
    return sum(1 << i for i, row in enumerate(out) if row & T == T)


def check(out, n):
    V = range(len(out))
    data = [(T, common(out, T)) for T in masks(V, n)]
    if not all(d for _, d in data):
        return None
    pre = [(P, common(out, P)) for P in masks(V, n-1)]
    U = [0 for _ in V]
    doubles = set()
    b2 = 0
    for T, d in data:
        if d.bit_count() == 1:
            U[d.bit_length()-1] |= T
        if d.bit_count() == 2:
            doubles.add(d)
            b2 += 1
    Z = [U[x] | (1 << x) for x in V]
    merged_ok = Counter()
    for x, v in combinations(V, 2):
        pair = (1 << x) | (1 << v)
        # Construct the smaller tournament independently on surviving vertices.
        survivors = [i for i in V if (1 << i) & pair == 0]
        new = (U[x] | U[v]) & ~pair
        smaller = [sum((1 << j) for j, y in enumerate(survivors) if out[i] & (1 << y))
                   | ((1 << len(survivors)) if not new & (1 << i) else 0)
                   for i in survivors]
        smaller.append(sum((1 << j) for j, y in enumerate(survivors) if new & (1 << y)))
        works = all(common(smaller, t) for t in masks(range(len(smaller)), n))
        if pair not in doubles:
            witnesses = [(P, R) for P, R in pre if not P & pair and not R & ~(Z[x] | Z[v])]
            assert bool(witnesses) == (not works)
            for P, R in witnesses:
                left = common(out, P | (1 << x))
                right = common(out, P | (1 << v))
                assert left and right and not left & right
                assert left & ~Z[v] == right & ~Z[x] == 0
        merged_ok[pair in doubles, works] += 1
    # The conclusion applies whenever no pair can be merged by this rule.
    if not any(success and count for (_, success), count in merged_ok.items()):
        for r in range(1, len(out) + 1):
            X = [x for x in V if Z[x].bit_count() <= r]
            rows = set(R for _, R in pre if R.bit_count() <= 2*r)
            minimal = [R for R in rows if not any(S != R and S & ~R == 0 for S in rows)]
            q = len(minimal)
            m = len(X)
            assert comb(r+q, q) * (m + 2*b2) >= m*m
            W = [set() for _ in V]
            for x in X:
                for R in minimal:
                    W[x].add(next(labels(R & ~Z[x])))
            for x, v in combinations(X, 2):
                if (1 << x) | (1 << v) not in doubles:
                    assert any((1 << y) & Z[v] for y in W[x])
                    assert any((1 << y) & Z[x] for y in W[v])
    return merged_ok


def regular7():
    # Every seven-player S_2 tournament is regular, since each indegree is >=3.
    V = range(7)
    def visit(x, out):
        if x == 7:
            yield out
            return
        later = list(range(x+1, 7))
        remaining = 3-out[x].bit_count()
        if 0 <= remaining <= len(later):
            for wins in combinations(later, remaining):
                temp = out.copy()
                for v in later:
                    if v in wins:
                        temp[x] |= 1 << v
                    else:
                        temp[v] |= 1 << x
                yield from visit(x+1, temp)
    yield from visit(0, [0 for _ in V])


def samples(m, count):
    rng = Random(902+m)
    for _ in range(count):
        out = [0]*m
        for x, y in combinations(range(m), 2):
            if rng.randrange(2):
                x, y = y, x
            out[x] |= 1 << y
        yield out


def run(n, order, source):
    total = has_property = 0
    combined = Counter()
    for out in source:
        total += 1
        result = check(out, n)
        if result is not None:
            has_property += 1
            combined.update(result)
    print(n, order, total, has_property, *(combined[a,b] for a in (False,True) for b in (False,True)))


if __name__ == '__main__':
    print('n M tournaments S_n pairs-no-double-fail pairs-no-double-work pairs-double-fail pairs-double-work')
    run(2, 7, regular7())
    run(2, 12, samples(12, 2000))
    run(3, 19, [[sum(1 << y for y in range(19) if pow((y-x)%19,9,19)==1) for x in range(19)]])
