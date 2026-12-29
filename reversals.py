"""Finite checks for the protected-arc bounds and the two-star exchange."""
from itertools import combinations
from random import Random


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def common(rows, target):
    winners = (1 << len(rows)) - 1
    for y in bits(target):
        winners &= ~(rows[y] | (1 << y))
    return winners


def inspect(rows, n):
    masks = [[] for _ in rows]
    pairs = {}
    for test in combinations(range(len(rows)), n):
        target = sum(1 << x for x in test)
        winners = common(rows, target)
        if not winners:
            return None
        if winners.bit_count() == 1:
            masks[winners.bit_length() - 1].append(target)
        if winners.bit_count() == 2:
            pairs.setdefault(winners, []).append(target)
    return masks, pairs


def data(rows, n):
    tests, pairs = inspect(rows, n)
    d = [row.bit_count() for row in rows]
    unprotected = list(rows)
    for x, family in enumerate(tests):
        for test in family:
            unprotected[x] &= ~test
    return d, unprotected, tests, pairs


def flip(rows, n, x, heads):
    assert not heads & ~rows[x]
    for y in bits(heads):
        rows[x] ^= 1 << y
        rows[y] ^= 1 << x
        assert inspect(rows, n) is not None


def check_bounds(rows, d, unprotected, tests, a, n):
    m = len(rows)
    assert all(v <= m - 1 - a for v in d)
    A = m * (m - 1)
    P = A // 2 - sum(u.bit_count() for u in unprotected)
    assert P <= sum(len(test) for test in tests) * n
    h = sorted(m - 1 - v for v in d)
    for k in range(1, m + 1):
        assert P >= 2 * sum(h[:k]) - k * h[k - 1]
        assert P * (A - k * (k - 1)) >= A * k * (2 * a - k + 1) or k == m
    assert P >= a * (a + 1)
    for x, choices in enumerate(unprotected):
        r = choices.bit_count()
        assert r * (r + 1 + 2 * (m - 1 - a - d[x])) <= m * (m - 1 - 2 * a)


def improve(rows, n, a):
    moves = [0, 0]
    while True:
        d, unprotected, tests, pairs = data(rows, n)
        counts = [0, 0]
        changed = False
        for t in range(max(d), -1, -1):
            high = sum(1 << x for x in range(len(rows)) if d[x] >= t)
            for x in bits(high):
                A = high & unprotected[x]
                counts[0] += 1
                if A.bit_count() < d[x] - t:
                    continue
                chosen = None
                if A.bit_count() == d[x] - t:
                    for y in bits(rows[x] & high & ~A):
                        counts[1] += 1
                        Z = unprotected[y] & high
                        for joint in pairs.get((1 << x) | (1 << y), []):
                            if joint & A:
                                Z &= ~joint
                        if not any(H & (1 << y) and
                                   not common(rows, H ^ (1 << y)) & Z
                                   for H in tests[x]):
                            chosen = y
                            break
                    if chosen is None:
                        continue
                before = sorted(d)
                if chosen is not None:
                    # Check the intermediate tournament in the same component.
                    flip(rows, n, x, A)
                    flip(rows, n, chosen, Z)
                    flip(rows, n, x, 1 << chosen)
                else:
                    flip(rows, n, x, A)
                assert sorted(row.bit_count() for row in rows) < before
                moves[int(chosen is not None)] += 1
                changed = True
                break
            if changed:
                break
        if not changed:
            check_bounds(rows, d, unprotected, tests, a, n)
            return moves + counts


def all_valid(m, n, a):
    # Recursively fill the rows, pruning by the necessary indegree condition.
    rows = [0] * m

    def visit(i):
        if i == m:
            if inspect(rows, n) is not None:
                yield list(rows)
            return
        old = rows[i]
        for pattern in range(1 << (m - i - 1)):
            rows[i] = old | (pattern << (i + 1))
            if rows[i].bit_count() > m - 1 - a:
                continue
            for j in range(i + 1, m):
                if not rows[i] & (1 << j):
                    rows[j] |= 1 << i
            if all(rows[j].bit_count() <= m - 1 - a for j in range(i + 1, m)):
                yield from visit(i + 1)
            for j in range(i + 1, m):
                rows[j] &= ~(1 << i)
        rows[i] = old

    yield from visit(0)


def examples(m, n, count):
    rng = Random(902 + m)
    good = 0
    while good < count:
        rows = [0] * m
        for x, y in combinations(range(m), 2):
            if rng.randrange(2):
                rows[x] |= 1 << y
            else:
                rows[y] |= 1 << x
        if inspect(rows, n) is not None:
            good += 1
            yield rows


def extensions():
    rng = Random(247)
    q = 19
    squares = {i * i % q for i in range(1, q)}
    core = [sum(1 << ((v + a) % q) for a in squares) for v in range(q)]
    for _ in range(10):
        rows = list(core)
        for i in range(19, 23):
            wins = rng.sample(range(i), 3)
            rows.append(sum(1 << y for y in wins))
            for j in range(i):
                if j not in wins:
                    rows[j] |= 1 << i
        assert inspect(rows, 3) is not None
        yield rows


def run(label, instances, n, a):
    total = [0] * 4
    count = 0
    for rows in instances:
        for i, z in enumerate(improve(rows, n, a)):
            total[i] += z
        count += 1
    print(label, "examples", count, "moves", *total[:2], "final inequalities", *total[2:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    for m, N, a in [(5, 1, 1), (7, 2, 3)]:
        run(f"all M={m} n={N}", all_valid(m, N, a), N, a)
    run("sample M=15 n=2", examples(15, 2, 60), 2, 3)
    run("Paley extensions M=23 n=3", extensions(), 3, 7)
