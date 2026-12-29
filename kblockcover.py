"""Exact finite checks of the common-direction argument, Python 3.10+."""

from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")


def scalar(a, b):
    return (a & b).bit_count() & 1


def kernel(rows, width):
    """Basis of the kernel of a binary matrix, represented by packed rows."""
    pivots = {}
    for value in rows:
        while value:
            j = value.bit_length()-1
            if j not in pivots:
                pivots[j] = value
                break
            value ^= pivots[j]
    vectors = []
    for j in range(width):
        if j in pivots:
            continue
        vector = 1 << j
        for i in sorted(pivots):
            if scalar(pivots[i], vector):
                vector |= 1 << i
        vectors.append(vector)
    return vectors


def inspect_intersections():
    checks = 0
    for triple in product(range(1, 16), repeat=3):
        directions = kernel(triple, 4)
        assert len(directions) >= 1
        direct = {a for a in range(16) if all(not scalar(x, a) for x in triple)}
        generated = {0}
        for v in directions:
            generated |= {a ^ v for a in generated}
        assert direct == generated
        checks += 1
    print("triple intersections", checks)


def trial(rng, n, p, k, g, blocks, levels):
    # Small examples exercise (3)-(5) without the asymptotic size assumptions.
    q = blocks*p
    sites = list(range(q))
    capacity = n//(4*k) if k else p
    domains = {}
    clusters = []
    for x in range(levels):
        width = n-4*(x+1)+k
        for site in sites:
            while True:
                rows = [rng.getrandbits(width) for _ in range(k)]
                if len(kernel(rows, width)) == width-k:
                    break
            domains[x, site] = rows
        for block in range(blocks):
            members = sites[block*p:(block+1)*p]
            rng.shuffle(members)
            for start in range(0, p, capacity):
                group = members[start:start+capacity]
                rows = [row for site in group for row in domains[x, site]]
                basis = kernel(rows, width)
                assert len(basis) >= width-k*len(group) >= n//2
                clusters.append((x, block, group, basis))
    t = g//(2*len(clusters))
    assert t >= 1
    target_maps = [[rng.getrandbits(p) << (site//p*p) for _ in range(g)]
                   for site in sites]
    block_maps = [[rng.getrandbits(n+k) for _ in range(q)] for _ in range(blocks)]

    def apply(columns, vector):
        out = 0
        while vector:
            bit = vector & -vector
            out ^= columns[bit.bit_length()-1]
            vector ^= bit
        return out

    chosen = []
    for columns in target_maps[:n]:
        rows = [sum(scalar(apply(block_maps[block], w), v) << j
                    for j, w in enumerate(columns))
                for _, block, _, basis in clusters for v in basis[:t]]
        allowed = kernel(rows, g)
        assert 2*len(allowed) >= g
        assert all(not scalar(row, label) for row in rows for label in allowed)
        chosen.append(apply(columns, rng.choice(allowed)))

    tested = tight = 0
    for x, block, group, basis in clusters:
        width = n-4*(x+1)+k
        rows = [apply(block_maps[block], a) & ((1 << width)-1) for a in chosen]
        for site in group:
            combined = rows + domains[x, site]
            assert all(not scalar(v, row) for row in combined for v in basis[:t])
            loss = len(kernel(combined, width))
            assert loss >= t
            tight += loss == t
            tested += 1
    assert tested == levels*q
    return len(clusters), tested, t, tight


if __name__ == "__main__":
    inspect_intersections()
    rng = Random(902)
    for args in ((64, 40, 0, 20, 2, 2), (64, 40, 1, 26, 2, 2),
                 (96, 56, 1, 50, 2, 2), (80, 44, 2, 44, 2, 2)):
        b, tested, t, tight = trial(rng, *args)
        print(f"k={args[2]}: clusters={b} sites by level={tested} common directions={t} equalities={tight}")
