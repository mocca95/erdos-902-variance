"""Exact overlap tests for two lists of distinct target tags, rho = 1/4."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb


TABLE = (1, 3, 3, 1)  # integer masses out of 8, table bit i is the win at i


def column(d, v):
    """Bit x of a column is the index read by player x."""
    return sum(((x & v).bit_count() % 2) << x for x in range(2**d))


def survivors(players, col, table):
    if col is None:  # a private tag of the other test
        return players
    return players & (0, ~col, col, -1)[table]


@lru_cache(None)
def tables(rows, first, second):
    """Enumerate all tables, merging branches with the same surviving players."""
    if not first or not second:
        return 0
    if not rows:
        return 1
    a, b = rows[0]
    return sum(w*tables(rows[1:], survivors(first, a, t), survivors(second, b, t))
               for t, w in enumerate(TABLE))


def direct(d, shared, delta, left, right):
    full = 2**(2**d)-1
    common = tuple(column(d, v) for v in shared)
    rows = (tuple((c, c ^ (bit*full)) for c, bit in zip(common, delta))
            + tuple((column(d, v), None) for v in left)
            + tuple((None, column(d, v)) for v in right))
    return tables(rows, full, full)


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p not in basis:
                basis[p] = v
                break
            v ^= basis[p]
    return len(basis)


def retained(rows):
    """Integer masses out of 4^len(rows) for independent retention at 3/4."""
    for mask in range(2**len(rows)):
        yield tuple(v for i, v in enumerate(rows) if mask >> i & 1), 3**mask.bit_count()


@lru_cache(None)
def extension(shared, private):
    return sum(w * 2**rank(shared+extra) for extra, w in retained(private))


def by_rank(d, shared, delta, left, right):
    """Exact and upper numerators on the common denominator 8^(n+k)."""
    k = len(left)
    exact = upper = 0
    for pairs, mass in retained(tuple(zip(shared, delta))):
        rows = tuple(v for v, bit in pairs)
        rs = rank(rows)
        if rank(tuple(2*v+bit for v, bit in pairs)) != rs:
            continue
        # Two private extensions of a compatible shared signature give
        # 2^(r+r'-rs) joint index lists. Bound r' by min(d,rs+k).
        a = extension(rows, left)
        b = extension(rows, right)
        assert b % 2**rs == 0
        exact += mass*a*(b // 2**rs)
        upper += mass*a*4**k * 2**min(d-rs, k)
    return exact, upper


@lru_cache(None)
def envelope(d, n, k):
    # t = d-rs. The two private rank gains are each at most min(t,J)
    # for independent J ~ Bin(k,3/4). Use the same denominator 8^(n+k).
    best = 0
    for t in range(d+1):
        moment = sum(comb(k, j)*3**j * 2**min(t, j) for j in range(k+1))
        best = max(best, 2**(d-t)*4**(n-k)*moment**2)

    # Compare to H 2^(-n) ((19+6 sqrt(2))/32)^k without rounding.
    a, b = 1, 0
    for _ in range(k):
        a, b = 19*a+12*b, 6*a+19*b
    scale = 2**d*4**n
    diff = best*4**k-scale*a
    assert diff <= 0 or diff**2 <= 2*(scale*b)**2
    assert (28**k-a)**2 >= 2*b*b and a <= 28**k
    return best


def check(d, shared, delta, left, right):
    n, k = len(shared)+len(left), len(left)
    assert len(delta) == len(shared) and len(right) == k
    observed = direct(d, shared, delta, left, right)
    exact, upper = by_rank(d, shared, delta, left, right)
    last = 2**d*4**n*7**k
    assert observed == exact <= upper <= last, (d, shared, delta, left, right)
    assert (exact == upper) == (d == 0 or k == 0)
    assert exact <= envelope(d, n, k) <= last
    return exact, upper, last


def exhaustive():
    # Swapping the two bits of a table preserves its law. Thus we can set
    # every private offset and the first offset of each shared tag to zero.
    for d, limit in ((0, 4), (1, 4), (2, 3), (3, 2)):
        count = 0
        for n in range(limit+1):
            for k in range(n+1):
                for vs in product(range(2**d), repeat=n+k):
                    for delta in product(range(2), repeat=n-k):
                        check(d, vs[:n-k], delta, vs[n-k:n], vs[n:])
                        count += 1
        print("Dimension", d, "through n", limit, "ordered cases", count)
        tables.cache_clear()


def examples():
    # The third shared projection is the sum of the first two, but the
    # third offset disagrees. Full retention makes joint success impossible.
    rows = (1, 2, 3)
    exact, upper, _ = check(2, rows, (0, 0, 1), (), ())
    assert exact == upper == 127
    assert check(2, rows, (0, 0, 0), (), ())[0] == 235
    print("Shared circuit, incompatible and compatible offsets",
          F(exact, 8**3), F(235, 8**3))

    # Distinct players may witness success, even on a single shared tag.
    assert check(1, (1,), (1,), (), ())[0] == 7
    basis = (1, 2, 4, 8)
    exact, upper, last = check(4, (), (), basis, basis)
    assert exact == 7**8 and upper == last == 7**4*8**4
    print("Disjoint bases, joint and one-sided bound", F(exact, 8**8), F(upper, 8**8))
    check(4, (1, 2, 4, 7), (0, 0, 0, 1), (8, 8, 0), (3, 4, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    exhaustive()
    examples()
