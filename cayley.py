"""Exact finite checks for cayley.md. Python 3.10+, standard library only."""
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def connection_masks(inverse):
    # Bit j encodes the jth connection set. A mask records which sets
    # contain a given element. The identity has mask zero.
    bits = len(inverse) // 2
    count = 1 << bits
    full = (1 << count) - 1
    masks = [0] * len(inverse)
    for i, a in enumerate(a for a, b in enumerate(inverse) if a < b):
        masks[a] = sum(1 << j for j in range(count) if (j >> i) & 1)
        masks[inverse[a]] = full ^ masks[a]
    assert all(masks[a] ^ masks[inverse[a]] == full for a in range(1, len(inverse)))
    return full, masks


def nonabelian():
    # Order 21. The action of Z/3Z on Z/7Z is multiplication by 2.
    G = range(21)

    def mul(a, b):
        i, x = divmod(a, 7)
        j, y = divmod(b, 7)
        return 7 * ((i+j) % 3) + (x + (1 << i) * y) % 7

    assert mul(1, 7) != mul(7, 1)
    inverse = [next(b for b in G if not mul(a, b)) for a in G]
    roots = {mul(x, x): x for x in G}
    assert len(roots) == len(G)
    for a, b in product(G, repeat=2):
        matches = [x for x in G if inverse[mul(x, a)] == mul(x, b)]
        assert matches == [mul(roots[mul(inverse[b], a)], inverse[a])]
    full, masks = connection_masks(inverse)
    n = 3
    events = []
    for A in combinations(G, n):
        if 0 in A or any(inverse[a] in A for a in A):
            continue
        mask = full
        for a in A:
            mask &= masks[a]
        assert mask.bit_count() == full.bit_count() >> n
        events.append((frozenset(A), mask))
    compatible = conflicts = 0
    for (A, f), (B, g) in combinations(events, 2):
        hits = (f & g).bit_count()
        if any(inverse[b] in A for b in B):
            assert not hits
            conflicts += 1
        else:
            assert hits == full.bit_count() >> (2*n - len(A & B))
            compatible += 1
    print("Nonabelian group of order 21")
    print("Square root identities", len(G)**2, "ordinary triples", len(events),
          "compatible pairs", compatible, "conflicting pairs", conflicts)


def shift(A, x, direction, m):
    return frozenset(((x + direction*a) % m, direction*s) for a, s in A)


def check_pairs(events, m, n, total):
    direct = inverse = mixed = conflicts = 0
    for (A, x, P, f), (B, y, Q, g) in combinations(events, 2):
        hits = (f & g).bit_count()
        if not hits:
            conflicts += 1
            continue
        same = len(P & Q)
        opposite = len(P & {(-q) % m for q in Q})
        assert hits == total >> (2*n - same - opposite)
        if same and opposite:
            mixed += 1
        elif same:
            assert same == len(A & shift(B, y-x, 1, m))
            direct += 1
        elif opposite:
            assert opposite == len(A & shift(B, -x-y, -1, m))
            inverse += 1
    assert min(direct, inverse, mixed, conflicts) > 0
    print("  Signed pairs with direct, inverse, mixed or conflicting matches",
          direct, inverse, mixed, conflicts)


def cyclic(m, n, pairs=False):
    G = range(m)
    full, masks = connection_masks([(-a) % m for a in G])
    checked, ordinary = {}, []
    unsigned = symmetric = free = 0
    succeeds = closed = full
    for P in combinations(G, n):
        for signs in product((1, -1), repeat=n):
            A = frozenset(zip(P, signs))
            if A in checked:
                continue
            orbit = {shift(A, x, d, m) for x in G for d in (1, -1)}
            assert len(orbit) in (m, 2*m)
            centered = [B for B in orbit if shift(B, 0, -1, m) == B]
            if len(orbit) == m:
                assert len(centered) == 1
                A = centered[0]
                symmetric += 1
            else:
                assert not centered
                free += 1
            seen, candidates = 0, []
            for x in G:
                f = full
                for a, s in A:
                    f &= masks[s*(a+x) % m]
                candidates.append(f)
                seen |= f
                Q = {(a+x) % m for a, s in A}
                if 0 not in Q and all((-q) % m not in Q for q in Q):
                    assert f.bit_count() == full.bit_count() >> n
                    if pairs:
                        ordinary.append((A, x, Q, f))
                else:
                    assert f.bit_count() <= full.bit_count() >> ((n+1)//2)
            if centered:
                assert all(candidates[x] == candidates[-x] for x in G)
                assert candidates[0].bit_count() == full.bit_count() >> (n//2)
            if len(set(signs)) == 1:
                unsigned += 1
                succeeds &= seen
            closed &= seen
            for B in orbit:
                assert B not in checked
                checked[B] = seen
    assert len(checked) == comb(m, n) * (1 << n)
    assert unsigned * m == comb(m, n)
    assert symmetric == (0 if n % 2 else comb(m//2, n//2) * (1 << (n//2)))
    assert (2*free + symmetric) * m == len(checked)

    # Rebuild each tournament and test every signed pattern directly,
    # including the positions where a possible witness is itself a target.
    queries = [(tuple(a if s == 1 else a+m for a, s in A), f)
               for A, f in checked.items()]
    for j in range(full.bit_count()):
        # Bit w in rows[a] or rows[a+m] says w beats or loses to a.
        rows = [0] * (2*m)
        for w in G:
            for a in G:
                if a != w:
                    win = (masks[(a-w) % m] >> j) & 1
                    rows[a if win else a+m] |= 1 << w
        for targets, f in queries:
            possible = (1 << m) - 1
            for t in targets:
                possible &= rows[t]
            assert bool(possible) == ((f >> j) & 1)
    print(m, n, unsigned, free, symmetric, full.bit_count(),
          succeeds.bit_count(), closed.bit_count())
    if (m, n) == (25, 2):
        assert (succeeds.bit_count(), closed.bit_count()) == (4076, 4060)
    if pairs:
        check_pairs(ordinary, m, n, full.bit_count())


if __name__ == "__main__":
    nonabelian()
    print("Cyclic M, n, unsigned orbits, free signed orbits, symmetric signed orbits,"
          " tournaments, S_n, n-e.c.")
    for size, lengths in [(7, (2, 3)), (11, (2, 3, 4, 5)), (13, (2, 3, 4)),
                          (17, (2,)), (19, (2, 3)), (25, (2,))]:
        for length in lengths:
            cyclic(size, length, pairs=(size, length) == (11, 3))
