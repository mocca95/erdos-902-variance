"""Exact finite checks for tags.md. Python 3, standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


def length(base, target):
    k, x = 0, F(1)
    while x > target:
        k, x = k + 1, x * base
    return k


@lru_cache(None)
def law(team, arrows):
    # Small exact search. There is no need to identify every equilibrium.
    s = len(team)
    for weight in range(1, 21):
        for p in product(range(weight + 1), repeat=s):
            if sum(p) == weight and all(
                sum(p[i] * ((i, j) in arrows) for i in range(s))
                >= sum(p[i] * ((j, i) in arrows) for i in range(s))
                for j in range(s)
            ):
                return tuple(F(x, weight) for x in p)
    raise AssertionError("equilibrium search cap exceeded")


@lru_cache(None)
def check_batch(matrix, q, delta):
    # Each row of the matrix encodes the opponents beaten by one player.
    k = length(1 - delta, F(1, 2 * q))
    m = len(matrix)
    h = len(matrix[0])
    assert len(set(zip(*matrix))) <= q
    assert min(map(sum, zip(*matrix))) >= m * delta
    wins = 0
    for draws in product(matrix, repeat=k):
        wins += all(map(any, zip(*draws)))
    prob = F(wins, m ** k)
    assert prob >= 1 - q * (1 - delta)**k >= F(1, 2)
    return prob


def reverse(matrix):
    return tuple(tuple(1 - x for x in column) for column in zip(*matrix))


def orient(matrix, regular):
    if regular:
        assert len(set(map(sum, matrix))) == len(set(map(sum, zip(*matrix)))) == 1
        left = 2 * sum(matrix[0]) >= len(matrix[0])
    else:
        left = all(map(any, zip(*matrix)))
    return (True, matrix) if left else (False, reverse(matrix))


def field(q, team, vectors, points):
    edges = [(i, j) for i, j in combinations(range(len(team)), 2)
             if team[i] != team[j]]
    s = len(team)
    ell = length(F(7, 8), F(1, 2*s))
    laws = set()
    least, count, sole = 1, 0, 0

    def dot(i, x):
        return sum(a*b for a, b in zip(vectors[team[i]], x)) % q

    for masks in product(range(2**q), repeat=len(edges)):
        prob = {}
        strings = [[[] for x in points] for _ in team]
        for (i, j), mask in zip(edges, masks):
            matrix = tuple(tuple((mask >> ((dot(j, x) - dot(i, y)) % q)) & 1
                                 for y in points) for x in points)
            use_i, oriented = orient(matrix, True)
            prob[(i, j) if use_i else (j, i)] = check_batch(oriented, q, F(1, 2))
            for a, b, game in ((i, j, matrix), (j, i, reverse(matrix))):
                for code, row in zip(strings[a], game):
                    code.append((team[b], row))
        for i in range(s):
            for j in set(team) - {team[i]}:
                assert len({tuple(row for t, row in code if t == j)
                            for code in strings[i]}) <= q
        p = law(team, tuple(sorted(prob)))
        laws.add(p)
        mass = {t: sum(p[i] for i in range(s) if team[i] == t) for t in team}
        exception = max(mass, key=mass.get)
        sole += mass[exception] == 1
        failure = 0
        for j in range(s):
            if team[j] == exception:
                continue
            assert sum(p[i] for i in range(s) if (i, j) in prob) >= F(1, 4)
            success = sum(p[i]*prob.get((i, j), 0) for i in range(s))
            assert success >= F(1, 8)
            least = min(least, success)
            failure += (1-success)**ell
        assert failure <= F(1, 2)
        count += 1
    print("q", q, "teams", team, "rules", count, "laws", len(laws),
          "mass-one cases", sole, "min batch bound", least, "batches", ell)


def irregular():
    least, count = 1, 0
    for bits in product(range(2), repeat=9):
        matrix = tuple(bits[i:i+3] for i in range(0, 9, 3))
        _, oriented = orient(matrix, False)
        least = min(least, check_batch(oriented, 3, F(1, 3)))
        count += 1
    print("3 by 3 matrices", count, "least oriented batch probability", least)


if __name__ == "__main__":
    field(2, (0, 0, 1, 2), ((1, 0), (0, 1), (1, 1)),
          tuple(product(range(2), repeat=2)))
    field(3, (0, 1, 2), ((1,), (1,), (2,)), ((0,), (1,), (2,)))
    irregular()
