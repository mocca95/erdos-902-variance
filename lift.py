"""Finite tests of the two last targets and the duplication exponent."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from operator import and_


def mask(vertices):
    return sum(1 << x for x in vertices)


def incoming(rows):
    full = (1 << len(rows)) - 1
    for i, row in enumerate(rows):
        assert 0 <= row <= full and not (row >> i) & 1
        for j in range(i):
            assert (row >> j ^ rows[j] >> i) & 1
    return [full ^ row ^ (1 << i) for i, row in enumerate(rows)]


def common(inc, targets):
    return reduce(and_, (inc[i] for i in targets), (1 << len(inc)) - 1)


def paley(q, n):
    squares = {i * i % q for i in range(1, q)}
    rows = [mask((x + d) % q for d in squares) for x in range(q)]
    inc = incoming(rows)
    # Every arc is the image of 0 -> 1 under some x -> a+d*x.
    for d in squares:
        assert len({i * d % q for i in range(q)}) == q
        assert {i * d % q for i in squares} == squares
    pair = inc[0] & inc[1]
    private = cases = 0
    for rest in combinations(range(2, q), n - 2):
        hit = pair
        for x in rest:
            hit &= inc[x]
        assert hit
        if hit.bit_count() != 1:
            continue
        private += 1
        p = hit.bit_length() - 1
        targets = (0, 1, *rest)
        h = [x for x in targets if not inc[x] & mask(targets)]
        assert len(h) <= 1
        choices = common(inc, (p, *h))
        assert choices
        for x in range(q):
            if choices >> x & 1:
                test = (*targets, x)
                assert x not in targets and x != p
                assert not common(inc, test)
                assert all(inc[y] & mask(test) for y in test)
                cases += 1
    assert private
    print("Paley", q, "private normalized lists", private, "extensions", cases)
    return rows


def example(base, old, large, n):
    width = 2 ** (n - 2)
    assert len(old) == len(base) == 7
    assert all(((large[x] >> y) & 1) == ((base[i] >> j) & 1)
               for i, x in enumerate(old) for j, y in enumerate(old))
    labels = [x for x in old for _ in range(width)]
    labels += [x for x in range(len(large)) if x not in old]
    rows = [mask(j for j, y in enumerate(labels)
                 if large[x] >> y & 1 or (x == y and i < j))
            for i, x in enumerate(labels)]
    # The whole tournament has S_n by projecting each test into large.
    return rows


def negative(base):
    rows = example(base, list(range(7)), base, 5)
    for r in range(4):
        # The four reserves split each group of eight.
        wins = mask(i for i in range(len(rows)) if (i + r) % 8 < 4)
        for i in range(len(rows)):
            if not wins >> i & 1:
                rows[i] |= 1 << len(rows)
        rows.append(wins)
    return rows


def check(base, rows, n, positive):
    width = 2 ** (n - 2)
    size = 7 * width
    reps = tuple(range(0, size, width))
    blocks = [((1 << width) - 1) << i for i in reps]
    inc = incoming(rows)
    ib = incoming(base)
    assert all(common(ib, s) for s in combinations(range(7), 2))
    t = n - 2
    for ell in (-1, 0, 1):
        top = ell < 0
        sample = reps if top else tuple(range(size))
        split = max(0, ell)
        spaces = [sample] * (t - split) + [range(size, len(rows))] * split
        draws = len(sample) ** (t - split) * (len(rows) - size) ** split
        old_sum = new_sum = violations = 0
        for targets in product(*spaces):
            win = common(inc, targets)
            labels = [i for i, block in enumerate(blocks) if win & block]
            reserves = win >> size
            old_sum += len(labels)
            new_sum += reserves.bit_count()
            if top:
                assert common(ib, [x // width for x in targets]) == mask(labels)
            if len(labels) <= 2 and reserves.bit_count() <= n:
                violations += 1
                source = common(ib, labels).bit_length() - 1
                assert source >= 0
                x = reps[source]
                assert not win & inc[x] & ((1 << size) - 1)
                remaining = [i for i in range(size, len(rows)) if win >> i & 1]
                extra = common(inc, remaining)
                if extra:
                    assert not common(inc, (*targets, x, extra.bit_length() - 1))
                else:
                    assert not common(inc, remaining)
        assert positive == (violations == 0)
        empirical = (F(old_sum, 3) + F(new_sum, n + 1)) / draws
        if top:
            bound = (sum(F(x.bit_count(), 7) ** t for x in base) / 3 +
                     sum(F((x & mask(reps)).bit_count(), 7) ** t
                         for x in rows[size:]) / (n + 1))
            assert empirical == bound
        else:
            db = max(x.bit_count() for x in base)
            dn = max(x.bit_count() for x in rows)
            weighted = 0
            for row in rows[size:]:
                c = F((row & ((1 << size) - 1)).bit_count(), size)
                q = F((row >> size).bit_count(), len(rows) - size)
                assert c * size + q * (len(rows) - size) <= dn
                weighted += c ** (t - split) * q ** split
            assert weighted * draws == new_sum
            bound = F(7, 3) * F(db + 1, 7) ** (t - split) + weighted / (n + 1)
            assert empirical <= bound
        assert (bound >= 1) == positive
        print("order", len(rows), "length", t, "draws", draws,
              "violations", violations, "bound", bound)


def exponent():
    def bounds(z):
        # log((1+z)/(1-z)) = 2 atanh(z).
        lo = sum(2 * z ** (2*i + 1) / (2*i + 1) for i in range(10))
        return lo, lo + 2 * z ** 21 / (21 * (1 - z * z))
    lower, upper = bounds(F(1, 3))
    low3, high3 = bounds(F(1, 5))
    t = F(4, 9)
    small = 1 - t - 2 * t * high3
    large = 1 - t - 2 * t * low3
    a, b = F(1460463, 10**6), F(1460464, 10**6)
    assert a * (a - 1) * large < (2 - a) * (1 - a * t) * lower
    assert b * (b - 1) * small > (2 - b) * (1 - b * t) * upper
    print("exponent between", a, "and", b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exponent()
    base = paley(7, 2)
    paley(19, 3)
    for q, n, old in ((67, 4, [0, 1, 10, 2, 19, 41, 45]),
                      (331, 5, [0, 1, 5, 2, 19, 7, 137])):
        check(base, example(base, old, paley(q, n), n), n, True)
    check(base, negative(base), 5, False)
