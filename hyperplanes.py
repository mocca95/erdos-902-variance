"""Arithmetic, group actions and two-moment checks for hyperplanes.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def logs(x):
    """Bound ln(x) for x >= 1 by the series for twice atanh."""
    assert x >= 1
    t = Q(x-1, x+1)
    n = 120
    v = 2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
    return v, v + 2*t**(2*n+1)/((2*n+1)*(1-t*t))


def constants():
    q, alpha, beta = 11, Q(".82"), Q(".244")
    a, C, gamma = Q(".407"), Q(".65998"), Q(".4075")
    assert Q(1, q) < Q(".0911") < Q(".0912")
    lo2, hi2 = logs(2)

    def binary(x):
        lo, hi = logs(x)
        return lo/hi2, hi/lo2

    L, upper = binary(2*alpha)
    b, top = binary(1/(2*beta))
    lam = 1/(upper+top)
    assert L+b > 1 and lam*L > gamma and lam-Q(1, q-1) > gamma
    g = Q(".9088")*binary(2*(1-beta))[0]-Q(".0912")*binary(1/(2*(1-alpha)))[1]
    assert g > gamma and gamma*(1-Q(1, 2000)) > a
    threshold = hi2 - a*a*lo2/binary(q)[1]
    assert threshold < C < Q(".66")
    assert threshold < Q(".659958")
    print("Rational comparisons passed. Union bound threshold < 0.659958.")
    print("Overlap and reserve estimates exceed 0.4075.")


def dot(a, b, q):
    return sum(u*v for u, v in zip(a, b)) % q


def shifts(q):
    """Two translations on different teams. Team 1 (zero-based) supplies the candidates."""
    vectors = [(1, 0), (1, 2), (0, 1), (2, 1)]
    targets = [(0, (0, 0)), (2, (0, 1)), (0, (1, 1)), (3, (2, 0))]
    candidates = [(1, (0, 0)), (1, (1, 1))]
    reserve = (1, 2)

    def indices(players, witnesses):
        return [(i, j, ((1 if i < j else -1)*(dot(vectors[j], x, q)
                         -dot(vectors[i], y, q))) % q)
                for i, x in witnesses for j, y in players] + [
                    (i, int(dot(vectors[i], reserve, q) == 0))
                    for i, x in players+witnesses]

    def shifted(players, a, b, c, d):
        return [(i, ((x+dot((a, b), vectors[i], q)) % q,
                     (y+dot((c, d), vectors[i], q)) % q))
                for i, (x, y) in players]

    base = indices(targets, candidates)
    orbits = [set(), set()]
    failures = 0
    for a, b, c, d in product(range(q), repeat=4):
        changed = shifted(targets, a, b, c, d)
        paired = shifted(candidates, a, c, b, d)
        assert indices(changed, paired) == base
        if indices(changed, shifted(candidates, a, b, c, d)) != base:
            failures += 1
        orbits[0].add(tuple(changed))
        orbits[1].add(tuple(t for t in changed if t[0] == 0))
    assert failures == q**4-q**3
    assert list(map(len, orbits)) == [q**4, q**2]
    print("q =", q, "ordered orbit", len(orbits[0]), "one team", len(orbits[1]),
          "without transpose failures", failures)

def collisions(q, tags, reserve_wins):
    """Enumerate the conditional second moment in dimension two.

    tags lists a team vector, the candidate's order relative to that team,
    and all target projections for one tag. Its entries may repeat.
    """
    points = list(product(range(q), repeat=2))
    H = len(points)

    def needs(x):
        return {(j, sign*(dot(v, x, q)-y) % q)
                for j, (v, sign, A) in enumerate(tags) for y in A}

    required = {x: needs(x) for x in points}
    e = sum(len(A)-1 for _, _, A in tags)
    single = prod(reserve_wins)*Q(1, 2)**len(required[0, 0])
    pairs = sum(prod(reserve_wins)*Q(1, 2)**len(a | b)
                for a in required.values() for b in required.values())
    cond = Q(0)
    for z in points:
        if z == (0, 0):
            continue
        extra = D = 0
        for v, sign, A in tags:
            b = dot(v, z, q)
            D += (b != 0)
            extra += len(set(A)-{(y+b) % q for y in A})
        for x in points:
            shifted = tuple((u+v) % q for u, v in zip(x, z))
            assert len(required[shifted]-required[x]) == extra
        assert (q-1)*(D-extra) <= e
        cond += Q(1, 2)**extra
    assert H*single*(1+cond) == pairs
    bound = (H*single)**2/pairs
    print("q =", q, "tags", len(tags), "extra entries", e,
          "second moment lower bound", bound)

    if q <= 3:
        # Enumerate assignments to all main bits, keeping the common reserve factor.
        games = sorted(set.union(*required.values()))
        masks = [sum(1 << i for i, g in enumerate(games) if g in req)
                 for req in required.values()]
        counts = [sum(w & k == k for k in masks) for w in range(1 << len(games))]
        factor = prod(reserve_wins)/len(counts)
        assert factor*sum(counts) == H*single
        assert factor*sum(x*x for x in counts) == pairs
        prob = factor*sum(x > 0 for x in counts)
        assert prob >= bound
        print(" main assignments", len(counts), "exact probability", prob)


def reserves():
    # One reserve candidate vs three main tags and a second reserve.
    # The first two main tags lie in the same team. Two targets share a tag.
    a, b = Q(".82"), Q(".244")
    vectors = [(1, 0), (1, 0), (0, 1)]
    H = 121
    levels = []
    for z in product(range(11), repeat=2):
        if z == (0, 0):
            continue
        active = [dot(v, z, 11) != 0 for v in vectors]
        p = [b if yes else a for yes in active] + [Q(1, 2)]
        exact = sum(prod(x if v else 1-x for x, v in zip(p, word))
                    for word in product([0, 1], repeat=4)
                    if all(word[j] for j in (0, 0, 1, 2, 3)))
        D = sum(active)
        F = 2*(2*a)**(3-D)*(2*b)**D
        assert 32*exact == F
        levels.append(F)
    assert len(levels) == H-1
    print("Reserve types", len(levels), "mean score with zero at origin", sum(levels)/H)


if __name__ == "__main__":
    constants()
    for q in (3, 11):
        shifts(q)
        collisions(q, [((1, 0), 1, [0, 0]), ((0, 1), -1, [1]),
                       ((1, 1), 1, [0, 1])], [Q(".18"), Q(".756")])
        collisions(q, [((0, 1), -1, range(q)), ((1, 1), 1, [0]),
                       ((1, 1), 1, [0, 1])], [Q(".756")])
    reserves()
