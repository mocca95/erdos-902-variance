"""Finite checks for typical.md. Run with Python 3.10+ and assertions enabled."""
from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, prod


def truth_tables(d):
    """Bit t of column b is coordinate b of the d-bit assignment t."""
    size = 1 << d
    full = (1 << size) - 1
    columns = []
    for b in range(d):
        if b < 3:
            raw = bytes([(0xAA, 0xCC, 0xF0)[b]]) * max(1, size // 8)
        else:
            width = 1 << (b - 3)
            raw = (bytes(width) + b'\xff' * width) * (size // (16 * width))
        columns.append(int.from_bytes(raw, 'little') & full)
    return full, columns


def subsets(n, j):
    return [sum(1 << x for x in t) for t in combinations(range(n), j)]


def miss(j, rows_outside):
    return F((2**j - 1)**rows_outside, 2**(j * rows_outside))


def mu(n, j, m):
    return sum(comb(m, s) * comb(n - m, j - s) * miss(j, m - s)
               for s in range(min(m, j) + 1))


def count_model(n, directed=False, lengths=None):
    """Enumerate assignments in parallel. Each event is a bit set."""
    games = list((permutations if directed else combinations)(range(n), 2))
    size = 1 << len(games)
    full, bits = truth_tables(len(games))
    win = dict(zip(games, bits))
    if not directed:
        win.update({(x, i): full ^ b for (i, x), b in zip(games, bits)})
    rows = range(n)
    out = {}
    for j in lengths or range(1, n + 1):
        tests = subsets(n, j)
        winners = []
        for t in tests:
            possible = []
            for i in rows:
                w = full
                for x in rows:
                    if t >> x & 1:
                        w &= win.get((i, x), 0)
                possible.append(w)
            winners.append(possible)
        for m in range(n + 1):
            good = {}
            first = (1 << m) - 1
            single_tests = {}
            for b in subsets(n, m):
                event = full
                for t, possible in zip(tests, winners):
                    covered = 0
                    for i in rows:
                        if b >> i & 1:
                            covered |= possible[i]
                    if b == first:
                        single_tests[t] = covered
                    event &= covered
                good[b] = event
            misses = {t: F(size - c.bit_count(), size) for t, c in single_tests.items()}
            assert all(q == miss(j, (first & ~t).bit_count()) for t, q in misses.items())
            assert sum(misses.values()) == mu(n, j, m)

            # Bit planes of Z_m give the first and second moments directly.
            planes = []
            for event in good.values():
                carry = event
                for r, old in enumerate(planes):
                    planes[r] ^= carry
                    carry &= old
                if carry:
                    planes.append(carry)
            z = sum(c.bit_count() << i for i, c in enumerate(planes))
            zz = sum((c & d).bit_count() << (i + h)
                     for i, c in enumerate(planes) for h, d in enumerate(planes))
            assert z == comb(n, m) * good[first].bit_count()
            by_overlap = 0
            for k in range(min(m, n - m) + 1):
                second = ((1 << m) - 1) << k
                joint = (good[first] & good[second]).bit_count()
                by_overlap += comb(m, k) * comb(n - m, k) * joint
                factors = []
                for t, possible in zip(tests, winners):
                    covered = 0
                    for i in rows:
                        if second >> i & 1:
                            covered |= possible[i]
                    factor = (1 - misses[t] - miss(j, (second & ~t).bit_count())
                              + miss(j, ((first | second) & ~t).bit_count()))
                    assert factor == F((single_tests[t] & covered).bit_count(), size)
                    factors.append(factor)
                out[n, j, m, k] = F(joint, size), prod(factors)
            assert zz == comb(n, m) * by_overlap
            if (n, j, m) == (7, 2, 7):
                extend_seven(good[first], games)
    return out


def extend_seven(live, games):
    """A successful prescribed 7-set on 8 vertices must succeed internally."""
    tests = subsets(8, 2)
    covers = [sum(1 << h for h, t in enumerate(tests) if t & w == t)
              for w in range(256)]
    full = (1 << len(tests)) - 1
    total = live.bit_count()
    assert total == 240
    single = joint = 0
    while live:
        assignment = (live & -live).bit_length() - 1
        live ^= 1 << assignment
        wins = [0] * 7
        for b, (i, x) in enumerate(games):
            if not (assignment >> b & 1):
                i, x = x, i
            wins[i] |= 1 << x
        for extra in range(128):  # outneighbourhood of vertex 7
            common = 0
            for i in range(6):
                common |= covers[wins[i] | (0 if extra >> i & 1 else 128)]
            if common | covers[wins[6] | (0 if extra >> 6 & 1 else 128)] == full:
                single += 1
                joint += (common | covers[extra]) == full
    # Independent counts per successful 7-set, explained in validation.md.
    assert (single, joint) == (64 * total, 2 * total)
    print(f'7 vertices, j=2: {total} successful tournaments out of {2**21}')
    print(f'8 vertices, j=2, m=7: {total * 128} extensions examined')
    print(f'  single={single}/{2**28}, joint(k=1)={joint}/{2**28}')


def merge_example(m, k, start, end):
    """Enumerate assignments to all free bits except the two being merged."""
    teams = [range(m)]
    if k:
        teams.append(range(k, k + m))
    tests = list(combinations(range(4), 2))
    pairs = list(permutations(range(4), 2))
    print(f'\nM=4 j=2 m={m} k={k}: initial probability {start}')
    print('bit  pivotal/free assignments     increase          new probability')
    merged = set()
    for pair in pairs:
        free = {}
        for i, x in pairs:
            if (i, x) != pair:
                for t in tests:
                    if x in t and i not in t:
                        label = (i, x, None if (i, x) in merged else t)
                        free.setdefault(label, len(free))
        full, columns = truth_tables(len(free))
        size = 1 << len(free)
        copies = [t for t in tests if pair[1] in t and pair[0] not in t]
        assert len(copies) == 2

        def success(a, b):
            def bit(i, x, t):
                if (i, x) == pair:
                    return a if t == copies[0] else b
                return columns[free[i, x, None if (i, x) in merged else t]]

            event = full
            for t in tests:
                for team in teams:
                    covered = 0
                    for i in team:
                        if i not in t:
                            covered |= bit(i, t[0], t) & bit(i, t[1], t)
                    event &= covered
            return event

        low, left, right, high = (success(a, b) for a in (0, full) for b in (0, full))
        assert low == left & right and high == high | left | right
        pivotal = (high & ~(left | right)).bit_count()
        before = F(sum(c.bit_count() for c in (low, left, right, high)), 4 * size)
        after = F(low.bit_count() + high.bit_count(), 2 * size)
        assert before == start and after - before == F(pivotal, 4 * size)
        print(f'{pair[0]}>{pair[1]}  {pivotal:6}/{size:<8}         {str(after-before):<16}  {after}')
        start = after
        merged.add(pair)
    assert start == end


def finite_checks():
    tournament, directed = {}, {}
    for n in range(1, 7):
        tournament.update(count_model(n))
        if n <= 5:
            directed.update(count_model(n, directed=True))
    tournament.update(count_model(7, lengths=[2]))
    for key, (actual, copies) in directed.items():
        assert tournament[key][1] == copies
        assert actual >= max(tournament[key][0], copies)
    print(f'\nMoment and miss checks: {len(tournament)} tournament and {len(directed)} directed (M,j,m,k) cases')
    print('M j m k   tournament                         test copies        directed')
    for key in [(4, 2, 3, 1), (4, 2, 4, 0), (5, 1, 3, 0), (5, 1, 3, 1),
                (5, 2, 4, 0), (5, 2, 4, 1), (5, 3, 5, 0)]:
        actual, copies = directed[key]
        print(*key, f'{str(tournament[key][0]):>12} {str(copies):>35} {str(actual):>15}')
    for m, k in [(3, 1), (4, 0)]:
        end, start = directed[4, 2, m, k]
        merge_example(m, k, start, end)


def threshold(N, j):
    """Bracket H_m - mu_m using binomial entropy and a hypergeometric moment."""
    M, d = 1 << N, 1 << j
    assert N & (N - 1) == 0 and 1 <= j <= N - 14 * (N.bit_length() - 1)
    A = D(comb(M, j))
    prec = N + 16
    down = Context(prec=prec, rounding=ROUND_FLOOR)
    up = Context(prec=prec, rounding=ROUND_CEILING)
    with localcontext() as ctx:
        ctx.prec = prec
        r = D(d - 1) / D(d)  # terminating, j < prec
        assert r * d == d - 1
        log_r = r.ln()
        MlogM = M * D(M).ln()

        def score(m):  # quick estimate only, verified below
            entropy = MlogM - m * D(m).ln() - (M - m) * D(M - m).ln()
            return entropy - A * (m * log_r).exp()

        lo, hi = 0, d * j * N
        assert hi + 1 <= M // 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if score(mid) >= -N:
                hi = mid
            else:
                lo = mid

        def bound(m, upper):
            # ln and exp are correctly rounded to nearest. Widen by one
            # representable step. Direct all other operations outwards.
            a, b = (up, down) if upper else (down, up)

            def widen(x, direction):
                return direction.next_plus(x) if direction is up else direction.next_minus(x)

            def xlogx(x, direction):
                return direction.multiply(D(x), widen(D(x).ln(), direction))

            h = a.subtract(a.subtract(xlogx(M, a), xlogx(m, b)), xlogx(M - m, b))
            if not upper:
                h = down.subtract(h, widen(D(M + 1).ln(), up))
            exponent = b.multiply(D(m), widen(log_r, b))
            if not upper:
                correction = up.divide(D(j * m), D(M * (d - 1)))
                exponent = up.add(exponent, correction)
            mu_bound = b.multiply(A, widen(exponent.exp(), b))
            return a.subtract(h, mu_bound)

        a = hi
        before = bound(a - 1, True).to_integral_value(rounding=ROUND_CEILING)
        at = bound(a, False).to_integral_value(rounding=ROUND_FLOOR)
        after = bound(a + 1, False).to_integral_value(rounding=ROUND_FLOOR)
        assert before < -N <= at and after >= N
        print(N, j, a, int(before), int(at), int(after))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions: omit -O and unset PYTHONOPTIMIZE.')
    finite_checks()
    print('\nM=2^N; F(m)=H_m-mu_m. Outward integer bounds.')
    print('N j a_j upper_F(a_j-1) lower_F(a_j) lower_F(a_j+1)')
    for n, lengths in [(128, (1, 2, 10, 30)), (256, (1, 8, 64, 128, 144))]:
        for length in lengths:
            threshold(n, length)
    print('All checks passed.')
