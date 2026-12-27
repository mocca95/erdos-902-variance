"""Finite tests for the query theorem and the affine team argument.

No randomness or external libraries. Success in the search means finding
n queried vertices with no common predecessor, including the other exposed
vertices in the check. The asymptotic results do not depend on these tests.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def minimum(rows, n, q):
    """rows is the collection of win masks against the q exposed vertices."""
    sets = (sum(1 << i for i in s) for s in combinations(range(q), n))
    return min(sum((x & s) == s for x in rows) for s in sets)


def strategies(M, n, q):
    """Exact optimal adaptive probability and fixed-list probability.

    The exposed row masks in E also include their relations to the other
    exposed vertices. R is the histogram of unexposed row masks. All
    identities in a single R-bin are interchangeable by deferred decisions.
    """
    @lru_cache(maxsize=None)
    def solve(E, R):
        if len(E) == q:
            rows = E + tuple(i for i, t in enumerate(R) for _ in range(t))
            ok = int(minimum(rows, n, q) == 0)
            return F(ok), F(ok)
        best = fixed = F()
        size = sum(R)
        for i, t in enumerate(R):
            if t == 0:
                continue
            A = list(R)
            A[i] -= 1
            added = tuple(row if i >> j & 1 else row | len(R)
                          for j, row in enumerate(E)) + (i,)
            win = base = F()
            for ones in product(*(range(v + 1) for v in A)):
                zeros = tuple(v - u for v, u in zip(A, ones))
                ways = prod(comb(v, u) for v, u in zip(A, ones))
                p = F(ways, 1 << (size - 1))
                u, v = solve(added, zeros + ones)
                win += p * u
                base += p * v
            best = max(best, win)
            fixed += F(t, size) * base
        return best, fixed
    return solve((), (M,))


def enumerate_stars(M, n, q, h):
    """Check the fixed-list computation and the loss-prefix double count."""
    pairs = [(i, j) for i in range(q) for j in range(i + 1, M)]
    count = prefixes = 0
    for bits in range(1 << len(pairs)):
        w = [0] * M
        for b, (i, j) in enumerate(pairs):
            if bits >> b & 1:
                w[i] |= 1 << j
            else:
                w[j] |= 1 << i
        count += minimum(w, n, q) == 0
        # A nonempty prefix ending before h+1 later losses.
        B = h + 1
        many = 0
        for s in range(1, 1 << q):
            if sum((w[i] & s) == s for i in range(s.bit_length(), q)) >= B:
                many += 1
        total = 0
        for H in combinations(range(q), h):
            u = (1 << min(H)) - 1
            for i in H:
                u &= w[i]
            total += (1 << u.bit_count()) - 1
        assert many * comb(B, h) <= total
        prefixes += many
    assert prefixes > 0
    return F(count, 1 << len(pairs)), prefixes, 1 << len(pairs)


def affine_probes():
    """For every affine subspace in dimension 3 and every affine bit,
    verify the single-test inequality as well as equality with the
    difference of the two constant probabilities under uniform sampling.
    """
    spaces = set()
    for x in range(8):
        for a, b, c in product(range(8), repeat=3):
            U = {x}
            for z in (a, b, c):
                U |= {t ^ z for t in U}
            spaces.add(tuple(sorted(U)))
    tested = 0
    for E in sorted(spaces):
        for a, b in product(range(8), range(2)):
            ones = sum(((a & x).bit_count() + b) % 2 for x in E)
            assert 2*ones - len(E) == len(E)*((ones == len(E)) - (ones == 0))
            tested += 1
    print("affine flats =", len(spaces), "affine restrictions =", tested)


def team_pairs():
    """All cross games on two full planes and the first upper-bound moment."""
    labels = range(4)
    masks = [(x | 4) for x in labels]

    def product_mask(x, y):
        return sum(y << (3 * i) for i in range(3) if x >> i & 1)

    # The matrix coefficients in the nine positions are independent.
    tests = tuple(tuple(product_mask(x, y) for y in masks) for x in masks)
    games = [tuple(sum((((A & t).bit_count() & 1) << j)
                       for j, t in enumerate(row)) for row in tests)
             for A in range(512)]
    blocked = [0, 0, 0]
    for g in games:
        # x beats all y, or one/two x leave no y beating both.
        union = min((1 + (a != b) for a, b in product(g, repeat=2)
                     if (a | b) == 15), default=0)
        if not union:
            assert any(all(row & (1 << j) == 0 for row in g) for j in labels)
        blocked[union] += 1
    print("teams: no / one / two external blockers =", blocked)

    checked = 0
    for s in (1, 2):
        for S in combinations(labels, s):
            need = sum(1 << x for x in S)
            values = [sum((row & need) == need for row in g) for g in games]
            mean = F(sum(values), len(games))
            assert mean == F(4, 2**s)
            assert F(sum(z*z for z in values), len(games)) <= mean**2 + mean
            assert 2*values.count(0) <= len(games)
            checked += len(games)
    print("team / target tests for moments =", checked)


def run():
    print("M n Q | best adaptive | fixed list")
    for args in ((6, 2, 2), (6, 2, 3), (6, 2, 4), (7, 2, 3), (8, 2, 3),
                 (8, 3, 3), (7, 3, 4)):
        adaptive, fixed = strategies(*args)
        assert 0 <= fixed <= adaptive <= 1
        print(*args, "|", adaptive, "|", fixed)
        if args == (6, 2, 4):
            value, marked, number = enumerate_stars(*args, h=1)
            assert fixed == value
            print("  enumerated transcripts =", number, "prefixes =", marked)
    affine_probes()
    team_pairs()


if __name__ == "__main__":
    run()
