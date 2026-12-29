"""Exact checks for the 15-player construction and the three-row reconstruction."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from operator import and_


def full(k):
    return (1 << k) - 1


def mask(vertices):
    return sum(1 << x for x in vertices)


def predecessors(rows):
    universe = full(len(rows))
    for i, row in enumerate(rows):
        assert 0 <= row <= universe and not row & (1 << i)
        for j in range(i):
            assert ((row >> j) ^ (rows[j] >> i)) & 1
    return [universe ^ row ^ (1 << i) for i, row in enumerate(rows)]


def common(incoming, targets):
    return reduce(and_, (incoming[x] for x in targets), full(len(incoming)))


def paley(q, n):
    squares = {i*i % q for i in range(1, q)}
    rows = [mask((x+d) % q for d in squares) for x in range(q)]
    incoming = predecessors(rows)
    # Every arc x -> x+d is the image of 0 -> 1 under t -> x+d*t.
    for d in squares:
        assert len({d*i % q for i in range(q)}) == q
        assert {d*i % q for i in squares} == squares
    pair = incoming[0] & incoming[1]
    witness = None
    tests = 0
    for rest in combinations(range(2, q), n-2):
        hit = pair
        for j in rest:
            hit &= incoming[j]
        assert hit
        if hit.bit_count() == 1 and witness is None:
            witness = (0, 1, *rest)
        tests += 1
    assert witness is not None
    p = common(incoming, witness).bit_length()-1
    print("Paley", q, "n", n, "normalized lists", tests, "critical", witness, "player", p)
    return rows, incoming, witness, p


X = full(15)
blocks = (31, 31 << 5, 31 << 10)
E = (0, 2, 5)
T = tuple(mask(t) for t in ((4, 9, 14), (0, 6, 11), (2, 7, 12), (1, 5, 10)))


def core(step):
    return [blocks[(b+step) % 3] | mask(5*b+(i+j) % 5 for j in (1, 2))
            for b in range(3) for i in range(5)]


def construct(base, incoming, critical, p):
    Fset, v = critical[:-3], critical[-3:]
    D = common(incoming, Fset)
    assert common(incoming, critical) == 1 << p
    # Core, then one copy per original, then two further copies of p.
    original = list(range(len(base))) + [p, p]
    copies = [[] for _ in base]
    for j, z in enumerate(original, 15):
        copies[z].append(j)
    rows = [0]*15
    for j, z in enumerate(original, 15):
        if z == p:
            e = E[copies[p].index(j)]
            omit = (1 << e) | (T[0] & ~blocks[e//5])
        else:
            omit = T[0] if base[p] & (1 << z) else 0
            if D & (1 << z):
                i = next(i for i, a in enumerate(v, 1) if not base[z] & (1 << a))
                omit |= T[i]
        assert len({(omit & b).bit_count() for b in blocks}) == 1
        other = mask(k for k, u in enumerate(original, 15)
                     if (u == z and k > j) or base[z] & (1 << u))
        rows.append((X ^ omit) | other)
        for i in range(15):
            if omit & (1 << i):
                rows[i] |= 1 << j
    bad, good = ([x | y for x, y in zip(rows, core(s))] + rows[15:] for s in (1, -1))
    ib, ig = predecessors(bad), predecessors(good)
    assert len(bad) == len(base)+17
    assert sum((a ^ b).bit_count() for a, b in zip(bad, good)) == 150
    for left, right in ((bad, good), (ib, ig)):
        for a, b in zip(left, right):
            for c, d in zip(left, right):
                assert (a & c).bit_count() == (b & d).bit_count()
    sample = (*E, *(copies[x][0] for x in Fset))
    assert not common(ib, sample)
    assert common(ig, sample) & (1 << 9)

    # Exhaust all core subsets and all original types of the base winner.
    # A winning original beats the original of every outside target.
    # If it is p, Q4 also beats all these targets. Verify this separately.
    for z, fibre in enumerate(copies):
        if base[p] & (1 << z):
            assert (good[9] & mask(fibre)) == mask(fibre)
    tests = 0
    for k in range(min(15, len(critical))+1):
        for subset in combinations(range(15), k):
            s = mask(subset)
            extra = [x for x, t in zip((p, *v), T) if k >= 4 or s & t]
            assert len(extra) <= k
            possible = common(incoming, extra)
            for z, fibre in enumerate(copies):
                if not possible & (1 << z):
                    continue
                tests += 1
                choices = fibre+[9] if z == p else fibre
                assert any(good[y] & s == s for y in choices)
    print("Order", len(good), "Gram checks per orientation", len(good)**2,
          "core and winner checks", tests)
    if len(critical) <= 4:
        total = 0
        for targets in combinations(ig, len(critical)):
            assert reduce(and_, targets)
            total += 1
        print("All positive lists checked", total)
    return good, bad


def inverse(a):
    n = len(a)
    aug = [list(map(F, row))+[F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        k = next(i for i in range(j, n) if aug[i][j])
        aug[j], aug[k] = aug[k], aug[j]
        aug[j] = [x/aug[j][j] for x in aug[j]]
        for i in range(n):
            if i != j and aug[i][j]:
                aug[i] = [x-aug[i][j]*y for x, y in zip(aug[i], aug[j])]
    return [row[n:] for row in aug]


def reconstruction(rows):
    n = len(rows)
    # Include the constant first. Find a basis of row functions by Gram elimination.
    v = [full(n), *rows]
    gram = [[F((a & b).bit_count()) for b in v] for a in v]
    work = [row[:] for row in gram]
    chosen = []
    for j in range(n+1):
        if work[j][j]:
            chosen.append(j)
            for i in range(j+1, n+1):
                f = work[i][j]/work[j][j]
                work[i] = [x-f*y for x, y in zip(work[i], work[j])]
    assert len(chosen) == n
    g = inverse([[gram[i][j] for j in chosen] for i in chosen])
    coeff = [F(i == 0) for i in chosen]
    bits = full(n)
    # Alternate wins and losses, reconstructing from counts through degree three.
    for i in range(1, 9):
        mixed = [sum(a*(v[j] & v[i] & v[k]).bit_count() for j, a in zip(chosen, coeff))
                 for k in chosen]
        new = [sum(x*y for x, y in zip(row, mixed)) for row in g]
        bits &= v[i] if i % 2 else ~v[i]
        coeff = new if i % 2 else [x-y for x, y in zip(coeff, new)]
        assert sum(x*gram[0][j] for j, x in zip(chosen, coeff)) == bits.bit_count()
    print("Reconstruction dimension", n, "successive counts", 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n, q in ((3, 19), (4, 67), (5, 331)):
        good, bad = construct(*paley(q, n))
        if n == 3:
            reconstruction(good)
            reconstruction(bad)
