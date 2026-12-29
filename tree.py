"""Finite checks for nested teams. Python 3.10+ standard library."""
from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable Python assertions")


def rank(rows):
    """Binary elimination with one integer per row."""
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def hierarchy():
    # One group. The same address in two layers or copies gives two nodes.
    # Give each active node its own formal variable, encoded by one bit.
    forest = (("A", 1, "000"), ("A", 1, "001"), ("A", 1, "002"),
              ("A", 1, "010"), ("A", 1, "100"), ("A", 2, "000"),
              ("A", 2, "001"), ("A", 2, "100"), ("A", 3, "000"),
              ("B", 1, "000"), ("B", 1, "010"), ("B", 2, "001"),
              ("B", 3, "000"))
    nodes = {}
    paths = {}
    for team in forest:
        layer, j, address = team
        vector = 0
        for k in range(j, 4):
            node = layer, j, address[:k]
            vector |= nodes.setdefault(node, 1 << len(nodes))
        paths[team] = vector

    cases = starts = contrasts = 0
    for size in range(1, len(forest)+1):
        for teams in combinations(forest, size):
            cases += 1
            lifted = []
            earlier = 0
            for k in range(1, 4):
                block = sum(bit for (_, _, a), bit in nodes.items() if len(a) == k)
                children = {(x, j, a[:k]): (x, j, a) for x, j, a in teams}
                refs = {}
                rows = []
                first = other = 0
                for child, team in children.items():
                    x, j, a = child
                    if j > k:
                        continue
                    full = paths[team]
                    local = nodes[child]
                    if j == k:
                        first += 1
                    else:
                        parent = x, j, a[:-1]
                        if parent not in refs:
                            refs[parent] = child
                            continue
                        ref = refs[parent]
                        full ^= paths[children[ref]]
                        local ^= nodes[ref]
                        other += 1
                    assert full & earlier == 0 and full & block == local
                    rows.append(local)
                    lifted.append(full)
                # Joint independence even after the references are fixed.
                joint = rows + [nodes[ref] for ref in refs.values()]
                assert rank(joint) == len(joint)
                parents = {(x, j, a[:k-1]) for x, j, a in teams}
                assert first <= sum(j == k for _, j, _ in teams)
                assert other <= size-len(parents)
                starts += first
                contrasts += other
                earlier |= block
            assert len(lifted) == rank(lifted) == size
    assert cases == 2**len(forest)-1
    print("Nonempty team subsets", cases, "starting rows", starts,
          "sibling differences", contrasts)


def messages():
    # All width-two assignments to the first four paths in hierarchy()
    # and a path active only at depth three. Blocks run low to high.
    law = Counter()
    strict = 0
    for a, b, c, d, e, f, g, h in product(range(4), repeat=8):
        paths = (a | b << 2 | d << 4, a | b << 2 | e << 4,
                 a | b << 2 | f << 4, a | c << 2 | g << 4, h << 4)
        rows = (a,), (b ^ c,), (d ^ e, d ^ f, h)
        lower = sum(rank(level) for level in rows)
        actual = rank(paths)
        assert actual >= lower
        strict += actual > lower
        # Condition on reference messages b and d. The remaining unused
        # reference g is free. Every point in the product law must occur.
        law[b, d, rows] += 1
    assert len(law) == 4**7 and set(law.values()) == {4}
    assert 0 < strict < law.total()
    print("Message assignments", law.total(), "strict rank inequalities", strict,
          "joint outcomes with two references", len(law))

    # Independently test the rank-loss estimate with r <= t/2.
    t, r = 6, 3
    losses = Counter(r-rank(rows) for rows in product(range(2**t), repeat=r))
    for b in range(1, r+1):
        tail = sum(n for loss, n in losses.items() if loss >= b)
        assert 0 < tail * 2**(b*(t-r)) <= 2**r * losses.total()
    print("Rank loss counts for three width-six rows",
          [losses[b] for b in range(r+1)])


def dot(x, y):
    return (x & y).bit_count() % 2


def projections():
    # Three blocks of two bits, with the six columns of each map in V=F_2^3.
    # Enumerate message tuples with the last block varying fastest.
    maps = {}
    for columns in ((1, 3, 2, 5, 4, 5), (1, 2, 4, 4, 1, 1), (6, 3, 3, 0, 0, 0)):
        images = [0]
        for a, b in zip(columns[::2], columns[1::2]):
            images = [v ^ z for v in images for z in (0, a, b, a ^ b)]
        maps[columns] = images

    # Two tags with four and three labels. Take all sets of differences
    # from fixed first labels. Include equal spaces with independent draws.
    spaces = [((0,), (0,)), ((0, 3), (0, 3)), ((0, 1), (0, 2, 4, 6)),
              ((0, 1, 2, 3), range(8))]
    ranks = Counter()
    drops = Counter()
    dead = 0
    for Y, Z in product(combinations(range(1, 8), 3), combinations(range(1, 8), 2)):
        labels_y = (5,) + tuple(5 ^ y for y in Y)
        labels_z = (6,) + tuple(6 ^ z for z in Z)
        # A fair game bit can satisfy every player on one tag exactly
        # when the label-dependent term is constant on that tag.
        ok_y = [len({dot(v, y) for y in labels_y}) == 1 for v in range(8)]
        ok_z = [len({dot(v, z) for z in labels_z}) == 1 for v in range(8)]

        def equations(v, w):
            return (sum(dot(v, y) << i for i, y in enumerate(Y)) |
                    sum(dot(w, z) << (3+i) for i, z in enumerate(Z)))

        for K, J in spaces:
            total = len(K)*len(J)
            weight = [sum(ok_y[v ^ a] and ok_z[v ^ b] for a, b in product(K, J))
                      for v in range(8)]
            perturb = {equations(a, b) for a, b in product(K, J)}
            base = rank(perturb)
            assert len(perturb) == 2**base
            for v, count in enumerate(weight):
                assert count * 2**base == total * (equations(v, v) in perturb)

            for columns, images in maps.items():
                # Project the constraint values modulo the perturbation
                # image. Compare suffix ranks with brute-force completions.
                cols = [equations(v, v) for v in columns]
                suffix = [rank([*perturb, *cols[i:]])-base for i in range(0, 7, 2)]
                assert suffix[3] == 0 and base+suffix[0] <= len(Y)+len(Z)
                ranks[suffix[0]] += 1
                counts = [weight[v] for v in images]
                for k in (2, 1, 0):
                    delta = suffix[k]-suffix[k+1]
                    assert 0 <= delta <= 2
                    parents = []
                    for i in range(0, len(counts), 4):
                        children = counts[i:i+4]
                        viable = sum(x > 0 for x in children)
                        if viable:
                            assert viable * 2**delta == 4
                            drops[delta] += 1
                        else:
                            dead += 1
                        parents.append(sum(children))
                    # The first parent sets all preceding messages to zero.
                    assert parents[0] * 2**(base+suffix[k]) == total * 4**(3-k)
                    assert set(parents) <= {0, parents[0]}
                    counts = parents
    assert set(ranks) == {0, 1, 2, 3} and set(drops) == {0, 1, 2} and dead
    print("Projected systems", ranks.total(), "counts by rank",
          [ranks[r] for r in range(4)])
    print("Viable prefixes by rank drop", [drops[r] for r in range(3)],
          "infeasible prefixes", dead)


if __name__ == "__main__":
    hierarchy()
    messages()
    projections()
