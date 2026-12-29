"""Exact path tests for blockers.md. The test game stops when A is empty."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


if not __debug__:
    raise RuntimeError("Run without -O")


def rounds(rate, cap):
    k = 0
    while rate**k < cap:
        k += 1
    return k


def check_game(size, templates, profiles, actual, b, d):
    """Project the process onto reserves, unblocked rows and tracked classes.

    Targets in P are treated as eliminating just themselves in P. This can
    only leave extra main players for the random steps. The fixed blocking
    list, when used, clears P. A uniform choice uses transitive reserve games.
    """
    s = len(templates)
    eta = Q(3, 4)
    u = rounds(Q(8, 7), 2*s/eta)
    v = rounds(Q(4, 3), 2*max(1, 9*d*u)/eta)
    steps = 2*b+u+v
    players = range(len(actual))
    all_rows = (1 << len(actual))-1
    corrected = [templates[j] for j in profiles]
    assert all(sum((c ^ a) >> y & 1 for c, a in zip(corrected, actual)) <= d
               for y in range(size))
    tests = [0, 0, 0, 0]

    @lru_cache(None)
    def visit(A, live, tracked, h, k):
        # Return normalized expected reserve count at stopping, and the
        # probability of finishing without a certificate that P was blocked.
        if not A or h == b or k == u+v:
            return Q(A.bit_count()), Q(bool(A and h < b and live))
        n = A.bit_count()
        for i in players:
            if 4*(actual[i] & A).bit_count() > 3*n:
                tests[0] += 1
                cost, failure = visit(A & ~actual[i], live & ~(1 << i),
                                      tracked & ~(1 << i), h+1, k)
                assert 4*cost <= n
                return 4*cost, failure

        tests[1] += 1
        if k < u:
            high = sum(1 << i for i in players if
                       8*(corrected[i] & A).bit_count() > 7*n)
            assert (high & tracked).bit_count() <= 8*d
            tests[2] += (high & tracked).bit_count()
            tracked &= ~high
        total = failure = Q(0)
        for y in range(size):
            if not (A >> y & 1):
                continue
            new_live = live & sum(1 << i for i in players if actual[i] >> y & 1)
            new_tracked = new_live & tracked
            if k < u:
                mask = sum(1 << i for i in players if corrected[i] >> y & 1)
                dropped = (new_tracked & ~mask).bit_count()
                tests[3] += dropped
                assert dropped <= d
                new_tracked &= mask
                assert (new_live & ~new_tracked).bit_count() <= 9*d*(k+1)
            # Earlier reserves beat later ones.
            cost, fail = visit(A & ((1 << y)-1), new_live, new_tracked, h, k+1)
            total += 2*cost/n
            failure += fail/n
        assert total <= n
        return total, failure

    cost, failure = visit((1 << size)-1, all_rows, all_rows, 0, 0)
    assert cost <= size and failure <= eta
    print("R", size, "profiles", s, "d", d, "steps", steps,
          "states", visit.cache_info().currsize, "expected cost %.9g" % cost)
    print("forced, random, high-profile drops, error drops:", *tests)


def bit_tests():
    for dim in [2, 3, 4, 5]:
        # A basis detects each of the nonzero linear forms, even after shifts.
        outcomes = 0
        for direction, shift, orientation in product(range(1, 1 << dim),
                                                      range(2), range(2)):
            answers = {((x & direction).bit_count()+shift+orientation) % 2
                       for x in [0]+[1 << j for j in range(dim)]}
            assert answers == {0, 1}
            outcomes += 1
        print("dimension", dim, "shifted balanced rules checked", outcomes)


if __name__ == "__main__":
    size = 53
    full = (1 << size)-1
    alt = sum(1 << j for j in range(0, size, 2))
    check_game(size, [alt, full ^ alt], [0, 1, 1], [alt, full ^ alt, full ^ alt], 2, 0)
    check_game(size, [full, alt, full ^ alt], [0, 1, 2],
               [full ^ alt, alt ^ 2, (full ^ alt) ^ 8], 2, 1)
    bit_tests()
