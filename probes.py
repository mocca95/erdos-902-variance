"""Exact list couplings on small rectangles for probes.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def uniform(R, s):
    return {x: Q(1, len(R)**s) for x in product(R, repeat=s)}


def distance(x, y):
    return sum(a != b for a, b in zip(x, y))


def coupling(R, s, new):
    # At every new prefix maximally couple a fresh uniform old entry
    # to the next conditional entry of the mixture.
    mass = Counter({((), ()): Q(1)})
    u = Q(1, len(R))
    for j in range(s):
        conditional = {}
        for x, p in new.items():
            conditional.setdefault(x[:j], Counter())[x[j]] += p
        joints = {}
        for prefix, row in conditional.items():
            total = sum(row.values())
            v = {i: row[i]/total for i in R}
            common = {i: min(v[i], u) for i in R}
            left = 1 - sum(common.values())
            pairs = {(i, i): val for i, val in common.items() if val}
            if left:
                for i in R:
                    for l in R:
                        val = (u-common[i])*(v[l]-common[l])/left
                        if val:
                            assert i != l
                            pairs[i, l] = val
            assert sum(pairs.values()) == 1
            assert sum(t for (i, l), t in pairs.items() if i != l) == left
            joints[prefix] = pairs
        updated = Counter()
        for (x, y), p in mass.items():
            for (i, l), t in joints[y].items():
                updated[x+(i,), y+(l,)] += p*t
        mass = updated
    old1, new1 = Counter(), Counter()
    for (x, y), p in mass.items():
        old1[x] += p
        new1[y] += p
    assert old1 == uniform(R, s) and new1 == new
    return mass


def example(s, steps):
    # Only the coupling is under test. Target laws are arbitrary.
    # All tested intersections have at least one row.
    R0 = tuple(range(5))
    choices = ({0, 1, 3}, {0, 1, 2, 4}, {0, 1, 2}, {0, 2, 3}, {0, 4})
    initial = uniform(R0, s)
    paths = {(): (R0, {(x, x): p for x, p in initial.items()})}
    cumulative = Q()
    for step in range(steps):
        children = {}
        for history, (R, distribution) in paths.items():
            weight = sum(distribution.values())
            old = uniform(R, s)
            fresh = {i: tuple(a for a in R if a in mask)
                     for i, mask in enumerate(choices) if i not in history}
            norm = sum((i+1)*len(T) for i, T in fresh.items())
            q = {i: Q((i+1)*len(T), norm) for i, T in fresh.items()}
            components, mixture = {}, Counter()
            for i, T in fresh.items():
                components[i] = uniform(T, s)
                for x, p in components[i].items():
                    mixture[x] += q[i]*p
            kernel = {}
            for (x, y), t in coupling(R, s, mixture).items():
                kernel.setdefault(x, []).append((y, t/old[x]))
                cumulative += weight*t*distance(x, y)
            for i, T in fresh.items():
                branch = Counter()
                for (start, x), p in distribution.items():
                    for y, t in kernel[x]:
                        if y in components[i]:
                            posterior = q[i]*components[i][y]/mixture[y]
                            branch[start, y] += p*t*posterior
                assert sum(branch.values()) == weight*q[i]
                y_law = Counter()
                for (_, y), p in branch.items():
                    y_law[y] += p/(weight*q[i])
                assert y_law == components[i]
                children[history+(i,)] = T, branch
        paths = children
        first = Counter()
        final = Q()
        for _, branch in paths.values():
            for (x, y), p in branch.items():
                first[x] += p
                final += p*distance(x, y)
        assert first == initial and 0 < final <= cumulative
        print("Length", s, "steps", step+1, "histories", len(paths),
              "final distance", final, "sum of step distances", cumulative)


if __name__ == "__main__":
    example(1, 4)
    example(2, 3)
    example(3, 2)
